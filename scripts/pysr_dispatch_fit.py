#!/usr/bin/env python3
# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Pareto-front symbolic regression fitter for a dispatch between methods.

The policy of the library (`src/gjp_auto.f90`) is not a fit: `gst` and `bogaert`
meet the accuracy criteria for every rule. This script shows which of the other
methods a fitted policy would take, and what that costs against the fastest
method of the input.

Pure Python/NumPy deterministic evolutionary + grammar-guided Pareto frontier
search (zero Julia dependency), with optional `--backend pysr` when PySR is
installed.

Input schema (CSV or JSON):
  method, n, alpha, beta, time_us, max_node_err, max_weight_err

Outputs:
  - Complexity-vs-loss Pareto frontier of closed-form decision rules over
    features (n, log2(n), abmax = max(|alpha|, |beta|), absum = alpha + beta)
    selecting the fastest method meeting the accuracy criteria.
  - Candidate Fortran `select_method_auto` threshold block.

Run:
  uv run --no-project --with numpy python scripts/pysr_dispatch_fit.py --self-test
  uv run --no-project --with numpy python scripts/pysr_dispatch_fit.py --input bench.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

DEFAULT_NODE_TOL = 1e-13
DEFAULT_WEIGHT_TOL = 1e-10


@dataclass(frozen=True)
class BenchRow:
    method: str
    n: int
    alpha: float
    beta: float
    time_us: float
    max_node_err: float
    max_weight_err: float


@dataclass(frozen=True)
class ProblemPoint:
    n: int
    alpha: float
    beta: float
    log2_n: float
    abmax: float
    absum: float
    is_legendre: bool
    best_method: str
    method_times: Dict[str, float]


@dataclass(frozen=True)
class ParetoCandidate:
    complexity: int
    accuracy: float
    regret_ratio: float
    rule_desc: str
    params: Dict[str, float]


def load_rows(path: Path) -> List[BenchRow]:
    if path.suffix.lower() == ".json":
        raw = json.loads(path.read_text(encoding="utf-8"))
        return [
            BenchRow(
                method=str(r["method"]),
                n=int(r["n"]),
                alpha=float(r["alpha"]),
                beta=float(r["beta"]),
                time_us=float(r["time_us"]),
                max_node_err=float(r["max_node_err"]),
                max_weight_err=float(r["max_weight_err"]),
            )
            for r in raw
        ]
    rows: List[BenchRow] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            rows.append(
                BenchRow(
                    method=r["method"].strip(),
                    n=int(r["n"]),
                    alpha=float(r["alpha"]),
                    beta=float(r["beta"]),
                    time_us=float(r["time_us"]),
                    max_node_err=float(r["max_node_err"]),
                    max_weight_err=float(r["max_weight_err"]),
                )
            )
    return rows


def make_synthetic_rows() -> List[BenchRow]:
    """Deterministic synthetic timing + accuracy grid for asymptotic complexities."""
    rows: List[BenchRow] = []
    n_grid = [4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 256, 512, 1024]
    ab_grid = [
        (0.0, 0.0),
        (0.5, 0.5),
        (-0.5, 0.5),
        (2.0, 1.0),
        (5.0, 3.0),
        (10.0, 8.0),
        (16.0, 12.0),
        (30.0, 20.0),
    ]
    for n in n_grid:
        for alpha, beta in ab_grid:
            abmax = max(abs(alpha), abs(beta))
            is_leg = alpha == 0.0 and beta == 0.0
            # bogaert: O(n), Legendre only, n >= 21
            if is_leg and n >= 21:
                rows.append(
                    BenchRow("bogaert", n, alpha, beta, 0.03 * n + 1.0, 2e-16, 5e-16)
                )
            # gw: O(n^2) tridiagonal QR, rock-solid for all alpha, beta
            rows.append(
                BenchRow("gw", n, alpha, beta, 0.012 * n * n + 1.5, 8e-16, 2e-15)
            )
            # rec: O(n^2) vectorized Halley; loses precision for huge abmax
            rec_err = 5e-16 if abmax <= 14.0 else 1e-10
            rec_time = (0.004 * n * n + 1.0) * (0.55 if alpha == beta else 1.0)
            rows.append(BenchRow("rec", n, alpha, beta, rec_time, rec_err, rec_err * 2))
            # glr: O(n) Taylor marching for moderate abmax
            glr_err = (
                6e-16
                if (n >= 24 and abmax <= 15.0)
                else (8e-16 if abmax <= 15.0 else 5e-11)
            )
            glr_time = 0.22 * n + 6.0 if n > 24 else 0.015 * n * n + 3.0
            rows.append(BenchRow("glr", n, alpha, beta, glr_time, glr_err, glr_err * 3))
            # imtqlx_dc: O(n^2), beats gw for large n and large abmax
            dc_time = 0.007 * n * n + 18.0
            rows.append(BenchRow("imtqlx_dc", n, alpha, beta, dc_time, 1e-15, 3e-15))
    return rows


def build_problem_points(
    rows: Sequence[BenchRow],
    node_tol: float,
    weight_tol: float,
) -> List[ProblemPoint]:
    grouped: Dict[Tuple[int, float, float], List[BenchRow]] = {}
    for r in rows:
        key = (r.n, r.alpha, r.beta)
        grouped.setdefault(key, []).append(r)

    points: List[ProblemPoint] = []
    for (n, alpha, beta), group in sorted(grouped.items()):
        valid = [
            r
            for r in group
            if math.isfinite(r.time_us)
            and r.time_us > 0.0
            and math.isfinite(r.max_node_err)
            and math.isfinite(r.max_weight_err)
            and r.max_node_err <= node_tol
            and r.max_weight_err <= weight_tol
        ]
        if not valid:
            # Fallback to minimum error method if none met strict tol
            valid = sorted(group, key=lambda r: max(r.max_node_err, r.max_weight_err))[
                :1
            ]
        method_times = {r.method: r.time_us for r in valid}
        best = min(valid, key=lambda r: r.time_us)
        points.append(
            ProblemPoint(
                n=n,
                alpha=alpha,
                beta=beta,
                log2_n=math.log2(max(n, 1)),
                abmax=max(abs(alpha), abs(beta)),
                absum=alpha + beta,
                is_legendre=(alpha == 0.0 and beta == 0.0),
                best_method=best.method,
                method_times=method_times,
            )
        )
    return points


def detect_tridiag_methods(points: Sequence[ProblemPoint]) -> Tuple[str, str]:
    """Detect the active tridiagonal QR and D&C method names present in the sweep."""
    names = set()
    for p in points:
        names.update(p.method_times.keys())
    base_method = "algo665" if "algo665" in names else "gw"
    dc_method = "algo665_dc" if "algo665_dc" in names else "imtqlx_dc"
    return base_method, dc_method


def evaluate_policy(
    points: Sequence[ProblemPoint],
    params: Dict[str, float],
    use_dc: bool = False,
    use_linear_glr_boundary: bool = False,
    base_method: str = "gw",
    dc_method: str = "imtqlx_dc",
) -> Tuple[float, float]:
    """Evaluate (classification accuracy, mean slowdown regret ratio >= 1.0)."""
    n_bogaert = params["n_bogaert"]
    ab_hi = params["ab_hi"]
    n_glr = params["n_glr"]
    n_glr_slope = params.get("n_glr_slope", 0.0)
    n_rec_min = params.get("n_rec_min", 0.0)
    n_dc = params.get("n_dc", 1e9)

    hits = 0
    ratios = []
    for p in points:
        if p.is_legendre and p.n >= n_bogaert and "bogaert" in p.method_times:
            pred = "bogaert"
        elif p.abmax > ab_hi:
            if use_dc and p.n >= n_dc and dc_method in p.method_times:
                pred = dc_method
            elif base_method in p.method_times:
                pred = base_method
            elif "gw" in p.method_times:
                pred = "gw"
            else:
                pred = p.best_method
        else:
            glr_cut = n_glr + (
                n_glr_slope * p.abmax if use_linear_glr_boundary else 0.0
            )
            if p.n >= glr_cut and "glr" in p.method_times:
                pred = "glr"
            elif p.n >= n_rec_min and "rec" in p.method_times:
                pred = "rec"
            elif base_method in p.method_times:
                pred = base_method
            else:
                pred = "gw"

        if pred == p.best_method:
            hits += 1
        best_t = p.method_times[p.best_method]
        if pred in p.method_times:
            ratios.append(p.method_times[pred] / best_t)
        else:
            # Penalize infeasible / inaccurate dispatch heavily
            ratios.append(100.0)

    acc = hits / max(len(points), 1)
    regret = float(np.mean(ratios)) if ratios else 1.0
    return acc, regret


def fit_native_pareto(
    points: Sequence[ProblemPoint], seed: int = 42
) -> List[ParetoCandidate]:
    """Deterministic grammar-guided + evolutionary Pareto frontier search."""
    rng = np.random.default_rng(seed)
    base_method, dc_method = detect_tridiag_methods(points)

    # Candidate grammar families ordered by symbolic complexity:
    #   C=3: Legendre Bogaert + static (ab_hi, n_glr)
    #   C=4: + n_rec_min threshold separating tridiag vs rec for small n
    #   C=5: + linear boundary n_glr + slope * abmax
    #   C=6: + n_dc threshold separating tridiag vs D&C for large abmax
    best_by_complexity: Dict[int, ParetoCandidate] = {}

    def record(c: int, acc: float, regret: float, desc: str, params: Dict[str, float]):
        cur = best_by_complexity.get(c)
        if (
            cur is None
            or (regret < cur.regret_ratio - 1e-9)
            or (abs(regret - cur.regret_ratio) <= 1e-9 and acc > cur.accuracy)
        ):
            best_by_complexity[c] = ParetoCandidate(c, acc, regret, desc, dict(params))

    n_vals = sorted({p.n for p in points})
    ab_vals = sorted({p.abmax for p in points})
    n_grid = sorted(
        set([16, 21, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024] + n_vals)
    )
    ab_grid = sorted(
        set(
            [
                5.0,
                8.0,
                10.0,
                12.0,
                14.0,
                15.0,
                16.0,
                20.0,
                25.0,
                30.0,
                50.0,
                80.0,
                100.0,
            ]
            + ab_vals
        )
    )

    # Complexity 3: (n_bogaert=21, ab_hi, n_glr) with base_method below n_glr
    for ab_hi in ab_grid:
        for n_glr in n_grid:
            params = {
                "n_bogaert": 21.0,
                "ab_hi": float(ab_hi),
                "n_glr": float(n_glr),
                "n_rec_min": 1e9,
            }
            acc, reg = evaluate_policy(
                points, params, base_method=base_method, dc_method=dc_method
            )
            record(
                3,
                acc,
                reg,
                (
                    f"leg&n>=21->bogaert; abmax>{ab_hi:g}->{base_method}; "
                    f"n>={n_glr:g}->glr; else {base_method}"
                ),
                params,
            )

    # Complexity 4: add rec below n_glr (n >= n_rec_min)
    for ab_hi in ab_grid:
        for n_glr in n_grid:
            for n_rec in (1, 4, 8, 12, 16, 24, 32):
                params = {
                    "n_bogaert": 21.0,
                    "ab_hi": float(ab_hi),
                    "n_glr": float(n_glr),
                    "n_rec_min": float(n_rec),
                }
                acc, reg = evaluate_policy(
                    points, params, base_method=base_method, dc_method=dc_method
                )
                record(
                    4,
                    acc,
                    reg,
                    (
                        f"leg&n>=21->bogaert; abmax>{ab_hi:g}->{base_method}; "
                        f"n>={n_glr:g}->glr; n>={n_rec}->rec; else {base_method}"
                    ),
                    params,
                )

    # Complexity 5: evolutionary refinement with n >= n_glr + slope * abmax
    seed4 = best_by_complexity[4].params
    pop = [dict(seed4, n_glr_slope=0.0)]
    for _ in range(100):
        pop.append(
            {
                "n_bogaert": float(rng.choice([21, 24, 32])),
                "ab_hi": float(rng.choice(ab_grid)),
                "n_glr": float(max(16, int(seed4["n_glr"] + rng.integers(-64, 129)))),
                "n_glr_slope": float(
                    rng.choice([-16.0, -8.0, -4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0, 8.0])
                ),
                "n_rec_min": float(rng.choice([1, 4, 8, 12, 16, 24])),
            }
        )
    for _gen in range(20):
        scored = []
        for ind in pop:
            acc, reg = evaluate_policy(
                points,
                ind,
                use_linear_glr_boundary=True,
                base_method=base_method,
                dc_method=dc_method,
            )
            scored.append((reg, -acc, ind))
            record(
                5,
                acc,
                reg,
                (
                    f"leg&n>={ind['n_bogaert']:g}->bogaert; "
                    f"abmax>{ind['ab_hi']:g}->{base_method}; "
                    f"n>={ind['n_glr']:g}+{ind['n_glr_slope']:g}*abmax->glr; "
                    f"n>={ind['n_rec_min']:g}->rec; else {base_method}"
                ),
                ind,
            )
        scored.sort(key=lambda t: (t[0], t[1]))
        elites = [t[2] for t in scored[:12]]
        next_pop = list(elites)
        while len(next_pop) < 60:
            p = dict(elites[int(rng.integers(0, len(elites)))])
            p["n_glr"] = float(max(8, round(p["n_glr"] + rng.normal(0.0, 16.0))))
            p["n_glr_slope"] = float(round(p["n_glr_slope"] + rng.normal(0.0, 1.5), 2))
            p["ab_hi"] = float(max(1.0, round(p["ab_hi"] + rng.normal(0.0, 1.5), 1)))
            next_pop.append(p)
        pop = next_pop

    # Complexity 6: add D&C threshold for high abmax and large n
    seed5 = best_by_complexity[5].params
    for n_dc in sorted(set([32, 48, 64, 96, 128, 192, 256, 512, 1024] + n_vals)):
        ind = dict(seed5, n_dc=float(n_dc))
        acc, reg = evaluate_policy(
            points,
            ind,
            use_dc=True,
            use_linear_glr_boundary=True,
            base_method=base_method,
            dc_method=dc_method,
        )
        record(
            6,
            acc,
            reg,
            (
                f"leg&n>={ind['n_bogaert']:g}->bogaert; "
                f"abmax>{ind['ab_hi']:g}&n>={n_dc:g}->{dc_method}; "
                f"abmax>{ind['ab_hi']:g}->{base_method}; "
                f"n>={ind['n_glr']:g}+{ind['n_glr_slope']:g}*abmax->glr; "
                f"n>={ind['n_rec_min']:g}->rec; else {base_method}"
            ),
            ind,
        )

    # Filter strictly non-dominated Pareto front (lower regret with complexity).
    front: List[ParetoCandidate] = []
    best_regret = float("inf")
    for c in sorted(best_by_complexity):
        cand = best_by_complexity[c]
        if cand.regret_ratio < best_regret - 1e-6:
            front.append(cand)
            best_regret = cand.regret_ratio
    return front


def emit_fortran_snippet(
    cand: ParetoCandidate, base_method: str = "algo665", dc_method: str = "algo665_dc"
) -> str:
    p = cand.params
    n_bog = int(round(p.get("n_bogaert", 21.0)))
    ab_hi = p.get("ab_hi", 15.0)
    n_glr = p.get("n_glr", 64.0)
    slope = p.get("n_glr_slope", 0.0)
    n_rec = int(round(p.get("n_rec_min", 1.0)))
    n_dc = p.get("n_dc", None)

    lines = [
        "  ! Fitted Pareto-optimal auto-dispatch thresholds (pysr_dispatch_fit.py)",
        f"  integer, parameter :: n_bogaert_min = {n_bog}",
        f"  real(dp), parameter :: ab_high_thresh = {ab_hi:.4f}_dp",
        f"  real(dp), parameter :: n_glr_base = {n_glr:.4f}_dp",
        f"  real(dp), parameter :: n_glr_slope = {slope:.4f}_dp",
        f"  integer, parameter :: n_rec_min = {n_rec}",
    ]
    if n_dc is not None:
        lines.append(f"  integer, parameter :: n_dc_min = {int(round(n_dc))}")
    lines += [
        "  if (alpha == 0.0_dp .and. beta == 0.0_dp .and. npts >= n_bogaert_min) then",
        '    method = "bogaert"',
        "  else if (max(abs(alpha), abs(beta)) > ab_high_thresh) then",
    ]
    if n_dc is not None:
        lines += [
            "    if (npts >= n_dc_min) then",
            f'      method = "{dc_method}"',
            "    else",
            f'      method = "{base_method}"',
            "    end if",
        ]
    else:
        lines.append(f'    method = "{base_method}"')
    lines += [
        "  else if (real(npts, dp) >= n_glr_base &",
        "      + n_glr_slope * max(abs(alpha), abs(beta))) then",
        '    method = "glr"',
        "  else if (npts >= n_rec_min) then",
        '    method = "rec"',
        "  else",
        f'    method = "{base_method}"',
        "  end if",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit Pareto-front quadrature dispatch policy."
    )
    parser.add_argument("--input", type=Path, help="Benchmark CSV or JSON file")
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run on deterministic synthetic fixture",
    )
    parser.add_argument("--backend", choices=("native", "pysr"), default="native")
    parser.add_argument("--node-tol", type=float, default=DEFAULT_NODE_TOL)
    parser.add_argument("--weight-tol", type=float, default=DEFAULT_WEIGHT_TOL)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    if args.self_test:
        rows = make_synthetic_rows()
    elif args.input is not None:
        rows = load_rows(args.input)
    else:
        parser.error("Provide --input <file> or --self-test")

    points = build_problem_points(rows, args.node_tol, args.weight_tol)
    if not points:
        print("ERROR: No benchmark points loaded", file=sys.stderr)
        return 1

    if args.backend == "pysr":
        try:
            from pysr import PySRRegressor  # type: ignore
        except ImportError as exc:
            print(
                f"ERROR: --backend pysr requires pysr installed ({exc})",
                file=sys.stderr,
            )
            return 2
        # Fit continuous GLR-vs-REC crossover log(t_rec / t_glr) on non-Legendre points
        X = np.array(
            [
                [p.n, p.log2_n, p.abmax, p.absum]
                for p in points
                if "rec" in p.method_times and "glr" in p.method_times
            ]
        )
        y = np.array(
            [
                math.log(p.method_times["rec"] / p.method_times["glr"])
                for p in points
                if "rec" in p.method_times and "glr" in p.method_times
            ]
        )
        model = PySRRegressor(
            niterations=40,
            binary_operators=["+", "-", "*", "/"],
            random_state=args.seed,
        )
        model.fit(X, y)
        print(model)
        return 0

    front = fit_native_pareto(points, seed=args.seed)
    print(f"Fitted Pareto front over {len(points)} (n, alpha, beta) problem points:")
    print(f"{'Complexity':>10} | {'Acc':>7} | {'MeanRegret':>10} | Rule")
    print("-" * 96)
    for cand in front:
        print(
            f"{cand.complexity:10d} | {cand.accuracy:7.3f} | "
            f"{cand.regret_ratio:10.4f} | {cand.rule_desc}"
        )

    base_method, dc_method = detect_tridiag_methods(points)
    best = front[-1]
    print("\nCandidate Fortran select_method_auto snippet:")
    print(emit_fortran_snippet(best, base_method=base_method, dc_method=dc_method))

    if args.self_test:
        if best.regret_ratio > 1.05 or best.accuracy < 0.90:
            print(
                f"SELF-TEST FAILED: acc={best.accuracy:.3f}, "
                f"regret={best.regret_ratio:.4f}",
                file=sys.stderr,
            )
            return 1
        print("SELF-TEST PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
