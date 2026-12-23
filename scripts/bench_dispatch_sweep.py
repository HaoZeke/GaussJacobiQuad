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
"""Paired timing and accuracy sweep across GaussJacobiQuad methods.

Produces a CSV with columns:
  method,n,alpha,beta,time_us,max_node_err,max_weight_err

which feeds directly into `scripts/pysr_dispatch_fit.py --input <csv>`.
Also measures `scale_interval` throughput ([-1, 1] vs affine non-integer power).
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "interfaces" / "PyInterface"))

METHODS_ALL: Tuple[str, ...] = (
    "bogaert",
    "gst",
    "rec",
    "glr",
    "gw",
    "algo665",
    "algo665_dc",
    "sturm",
)

DEFAULT_N: Tuple[int, ...] = (8, 16, 24, 32, 48, 64, 96, 128, 256, 512, 1024)
DEFAULT_AB: Tuple[Tuple[float, float], ...] = (
    (0.0, 0.0),
    (-0.5, -0.5),
    (0.5, 0.5),
    (0.5, 2.0),
    (2.0, 5.0),
    (5.0, 5.0),
    (10.0, 0.5),
    (0.5, 12.0),
    (20.0, 1.0),
    (30.0, 1.0),
    (30.0, 30.0),
    (50.0, 1.0),
    (50.0, 50.0),
    (80.0, 1.0),
    (-0.9, 0.5),
)


def mp_jacobi_p_dp(n: int, a_mp, b_mp, x_mp):
    """Evaluate P_n^{(a,b)}(x) and its derivative in high-precision mpmath."""
    pm1 = a_mp * 0 + 1
    ab = a_mp + b_mp
    amb = a_mp - b_mp
    p = (amb + (ab + 2) * x_mp) / 2
    for k in range(1, n):
        twok_ab = 2 * k + ab
        A = 2 * (k + 1) * (k + ab + 1) * twok_ab
        B = (twok_ab + 1) * (a_mp * a_mp - b_mp * b_mp)
        C = twok_ab * (twok_ab + 1) * (twok_ab + 2)
        D = 2 * (k + a_mp) * (k + b_mp) * (twok_ab + 2)
        pa1 = ((B + C * x_mp) * p - D * pm1) / A
        pm1 = p
        p = pa1
    two_n_ab = 2 * n + ab
    pp = (n * (amb - two_n_ab * x_mp) * p + 2 * (n + a_mp) * (n + b_mp) * pm1) / (
        (1 - x_mp * x_mp) * two_n_ab
    )
    return p, pp


def verify_rule_mpmath(
    x: np.ndarray, w: np.ndarray, n: int, alpha: float, beta: float
) -> Tuple[float, float]:
    """Certify (x, w) directly against 35-digit mpmath Jacobi ODE/weights.

    Checks global invariants (finiteness, strict monotonicity, positive weights,
    zeroth moment) plus exact 35-digit node & weight errors at representative
    indices (endpoints, interior, median) so SciPy float64 LAPACK inaccuracy
    never contaminates the ground truth.
    """
    import mpmath as mp

    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(w))):
        return float("inf"), float("inf")
    if np.any(w <= 0.0) or np.any(np.diff(x) <= 0.0):
        return float("inf"), float("inf")
    if x[0] <= -1.0 or x[-1] >= 1.0:
        return float("inf"), float("inf")

    mp.mp.dps = 35
    a_mp = mp.mpf(alpha)
    b_mp = mp.mpf(beta)
    mu0 = (
        mp.power(2, a_mp + b_mp + 1)
        * mp.gamma(a_mp + 1)
        * mp.gamma(b_mp + 1)
        / mp.gamma(a_mp + b_mp + 2)
    )
    sum_err = abs(mp.fsum([mp.mpf(float(wi)) for wi in w]) - mu0) / abs(mu0)
    if sum_err > mp.mpf("1e-6"):
        return float("inf"), float(sum_err)

    C_mp = (
        mp.power(2, a_mp + b_mp + 1)
        * mp.gamma(n + a_mp + 1)
        * mp.gamma(n + b_mp + 1)
        / (mp.gamma(n + a_mp + b_mp + 1) * mp.factorial(n))
    )

    if n <= 16:
        sample_idx = list(range(n))
    else:
        sample_idx = sorted(
            {
                0,
                1,
                2,
                n // 4,
                n // 2 - 1,
                n // 2,
                (3 * n) // 4,
                n - 3,
                n - 2,
                n - 1,
            }
        )

    max_node_err = 0.0
    max_wt_err = float(sum_err)
    w_peak = float(np.max(np.abs(w)))
    w_floor = max(1e-30, 1e-12 * w_peak)

    for idx in sample_idx:
        xi = mp.mpf(float(x[idx]))
        p, pp = mp_jacobi_p_dp(n, a_mp, b_mp, xi)
        if pp == 0:
            return float("inf"), float("inf")
        dx = p / pp
        x_exact = xi - dx
        # One extra Newton step in 35-digit mpmath if dx is non-tiny
        if abs(dx) > mp.mpf("1e-10"):
            p2, pp2 = mp_jacobi_p_dp(n, a_mp, b_mp, x_exact)
            if pp2 != 0:
                x_exact = x_exact - p2 / pp2
            p2, pp_ex = mp_jacobi_p_dp(n, a_mp, b_mp, x_exact)
        else:
            _, pp_ex = mp_jacobi_p_dp(n, a_mp, b_mp, x_exact)
        w_exact = C_mp / ((1 - x_exact * x_exact) * pp_ex * pp_ex)

        n_scale = max(abs(float(x_exact)), 1e-30)
        n_err = float(abs(xi - x_exact)) / n_scale
        w_scale = max(abs(float(w_exact)), w_floor)
        w_err = float(abs(mp.mpf(float(w[idx])) - w_exact)) / w_scale
        if n_err > max_node_err:
            max_node_err = n_err
        if w_err > max_wt_err:
            max_wt_err = w_err

    # Verify global sum and basic spacing against exact first moment mu1 too
    mu1 = mu0 * (b_mp - a_mp) / (a_mp + b_mp + 2)
    m1 = mp.fsum([mp.mpf(float(w[i])) * mp.mpf(float(x[i])) for i in range(n)])
    m1_err = float(abs(m1 - mu1) / max(abs(mu0), mp.mpf("1e-30")))
    if m1_err > 1e-6:
        max_node_err = max(max_node_err, m1_err)
    return max_node_err, max_wt_err


def time_call(fn, repeats: int, min_total_s: float = 0.01) -> float:
    """Return median call duration in microseconds after 1 warmup call."""
    fn()
    samples: List[float] = []
    t_start = time.perf_counter()
    for _ in range(repeats):
        t0 = time.perf_counter_ns()
        fn()
        t1 = time.perf_counter_ns()
        samples.append((t1 - t0) / 1e3)
        if len(samples) >= 5 and (time.perf_counter() - t_start) >= min_total_s:
            break
    samples.sort()
    return samples[len(samples) // 2]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="GaussJacobiQuad timing + accuracy sweep"
    )
    parser.add_argument(
        "--lib", type=Path, default=None, help="Path to libgjp_cinterp.so"
    )
    parser.add_argument("--out", type=Path, required=True, help="Output CSV path")
    parser.add_argument(
        "--max-n", type=int, default=1024, help="Maximum n to benchmark"
    )
    parser.add_argument(
        "--repeats", type=int, default=25, help="Max timing repeats per case"
    )
    args = parser.parse_args(argv)

    if args.lib is not None:
        os.environ["GJP_CINTERP"] = str(args.lib.resolve())

    import gauss_jacobi_quad as gjq

    print(f"lib={os.environ.get('GJP_CINTERP', '<default>')}")

    n_grid = [n for n in DEFAULT_N if n <= args.max_n]
    rows: List[Dict[str, object]] = []

    for n in n_grid:
        for alpha, beta in DEFAULT_AB:
            is_leg = alpha == 0.0 and beta == 0.0
            for method in METHODS_ALL:
                if method == "bogaert" and (not is_leg or n < 21):
                    continue
                if method == "sturm" and n > 256:
                    continue
                if method == "gw" and n > 512:
                    continue
                try:
                    x, w = gjq.gauss_jacobi(n, alpha, beta, method=method)
                    node_err, wt_err = verify_rule_mpmath(x, w, n, alpha, beta)
                    dt_us = time_call(
                        lambda m=method: gjq.gauss_jacobi(n, alpha, beta, method=m),
                        repeats=args.repeats,
                    )
                except Exception as exc:
                    print(f"  SKIP {method} n={n} a={alpha} b={beta}: {exc}")
                    continue
                rows.append(
                    {
                        "method": method,
                        "n": n,
                        "alpha": alpha,
                        "beta": beta,
                        "time_us": f"{dt_us:.3f}",
                        "max_node_err": f"{node_err:.3e}",
                        "max_weight_err": f"{wt_err:.3e}",
                    }
                )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "method",
                "n",
                "alpha",
                "beta",
                "time_us",
                "max_node_err",
                "max_weight_err",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    # Measure interval scaling overhead on [-3.7, 11.3] (integer & non-integer power)
    for n_sc in (64, 256, 1024):
        x_leg, w_leg = gjq.gauss_jacobi(n_sc, 0.0, 0.0, method="bogaert")
        x_jac, w_jac = gjq.gauss_jacobi(n_sc, 0.3, 0.4, method="glr")
        t_unit = time_call(
            lambda n=n_sc: gjq.gauss_jacobi(n, 0.0, 0.0, method="bogaert"),
            repeats=args.repeats,
        )
        t_scaled_int = time_call(
            lambda x=x_leg, w=w_leg: gjq.gauss_jacobi_scale(x, w, 0.0, 0.0, -3.7, 11.3),
            repeats=args.repeats,
        )
        t_glr_unit = time_call(
            lambda n=n_sc: gjq.gauss_jacobi(n, 0.3, 0.4, method="glr"),
            repeats=args.repeats,
        )
        t_scaled_frac = time_call(
            lambda x=x_jac, w=w_jac: gjq.gauss_jacobi_scale(x, w, 0.3, 0.4, -3.7, 11.3),
            repeats=args.repeats,
        )
        print(
            f"scale_bench n={n_sc:4d}: bogaert[-1,1]={t_unit:8.2f}us "
            f"scale_int[-3.7,11.3]={t_scaled_int:8.2f}us | "
            f"glr[-1,1]={t_glr_unit:8.2f}us "
            f"scale_frac[-3.7,11.3]={t_scaled_frac:8.2f}us"
        )

    print(f"Wrote {len(rows)} benchmark rows to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
