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
"""Measure the shipped rules against 60-digit references.

Every method runs on ``NPTS`` x ``PAIRS``: orders from 1 to 10^4, parameters
near -1, large parameters, and strongly unequal ones. ``reference_rule.py``
supplies the reference, and ``GJP_CINTERP`` names the shared library.

A row of the CSV is one rule. ``method`` is the name given to
``gauss_jacobi_rule_c``, or ``ends`` for a rule of ``gauss_jacobi_ends_c``, whose
fixed end nodes are then in the column ``ends``. The other columns are

``node_abs``
    largest absolute node error
``node_rel``
    largest ``|dx| / |x|`` over the nodes that are not zero
``end_rel``
    largest relative error of ``1 - x`` and ``1 + x``, which are formed from the
    rounded ``x`` for a named method and returned by ``gauss_jacobi_ends_c``
``weight_rel``
    largest relative weight error, over the weights in the normal binary64
    range
``weight_peak``
    largest weight error divided by the largest weight
``log_rel``
    largest error of the logarithm of a weight, divided by its magnitude or by 1
    if that is larger
``bary_rel``
    largest relative error of a barycentric weight, up to ``n = BARY_MAX``
``under``
    number of reference weights below the normal binary64 range

An error is formed from the difference to the leading part of the reference,
which is exact, and the trailing part.

``--summary`` prints the tables of the manual from such a file.
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

NPTS: Tuple[int, ...] = (
    *(1, 2, 3, 5, 8, 10, 16, 20, 21, 32, 64, 100, 128, 256, 257, 512),
    *(1000, 2048, 5000, 10000),
)
PAIRS: Tuple[Tuple[float, float], ...] = (
    (0.0, 0.0),
    (-0.5, -0.5),
    (0.5, 0.5),
    (-0.5, 0.3),
    (1.0, 1.0),
    (2.0, 0.0),
    (5.0, 5.0),
    (20.0, 20.0),
    (100.0, 100.0),
    (512.0, 512.0),
    (-0.9, -0.9),
    (-0.99, 0.3),
    (-0.999999, 0.0),
    (-0.999999, -0.99999),
    (-1.0 + 1e-10, -1.0 + 1e-10),
    (50.0, -0.9),
    (100.0, 0.0),
    (0.0, 300.0),
)
METHODS: Tuple[str, ...] = (
    "gst",
    "auto",
    "rec",
    "glr",
    "bogaert",
    "sturm",
    "algo665_dc",
    "algo665",
    "gw",
    "ends",
)
# Codes of gauss_jacobi_ends_c.
ENDS: Dict[str, int] = {"none": 0, "left": 1, "right": 2, "both": 3}
# Status of a weight above the binary64 range.
ERR_BOUNDS = 7
# The full eigenvector matrix of ``gw`` needs n^2 storage and n^3 work.
GW_MAX = 2048
# The expansion of ``bogaert`` starts here.
BOGAERT_MIN = 21
# The reference for the barycentric weights takes n^2 products.
BARY_MAX = 128
METRICS = (
    "node_abs",
    "node_rel",
    "end_rel",
    "weight_rel",
    "weight_peak",
    "log_rel",
    "bary_rel",
)
FIELDS = ("method", "ends", "n", "alpha", "beta", "status", *METRICS, "under")

# Orders and measures of the tables in the manual.
RANGES: Tuple[Tuple[int, int], ...] = ((1, 10), (16, 100), (128, 512), (1000, 10000))
RULE_TABLES: Tuple[Tuple[str, str], ...] = (
    ("node_abs", "Largest absolute error of a node"),
    ("node_rel", "Largest relative error of a node"),
    ("weight_rel", "Largest relative error of a weight"),
    ("weight_peak", "Largest error of a weight over the largest weight of the rule"),
)
ENDS_COLUMNS: Tuple[Tuple[str, str], ...] = (
    ("node_rel", "x"),
    ("end_rel", "1-x, 1+x"),
    ("weight_rel", "weight"),
    ("log_rel", "log(weight)"),
    ("bary_rel", "barycentric weight"),
)

Row = Dict[str, object]
_LIB: Optional[ctypes.CDLL] = None


def library() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        lib = ctypes.CDLL(os.environ["GJP_CINTERP"])
        array = ctypes.POINTER(ctypes.c_double)
        exponents = [ctypes.c_int, ctypes.c_double, ctypes.c_double]
        lib.gauss_jacobi_rule_c.argtypes = [*exponents, array, array, ctypes.c_char_p]
        lib.gauss_jacobi_rule_c.restype = ctypes.c_int
        lib.gauss_jacobi_ends_c.argtypes = [*exponents, ctypes.c_int, *[array] * 6]
        lib.gauss_jacobi_ends_c.restype = ctypes.c_int
        _LIB = lib
    return _LIB


def _pointer(values: Optional[np.ndarray]):
    if values is None:
        return None
    return values.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def rule(n: int, a: float, b: float, method: str) -> Tuple[int, np.ndarray, np.ndarray]:
    """Status, nodes and weights of a named method."""
    x, w = np.empty(n), np.empty(n)
    status = library().gauss_jacobi_rule_c(
        n, a, b, _pointer(x), _pointer(w), method.encode()
    )
    return status, x, w


def ends_rule(
    n: int, a: float, b: float, ends: str, weights: bool = True
) -> Tuple[int, Dict[str, Optional[np.ndarray]]]:
    """Status and all outputs of a rule with the given fixed end nodes."""
    names = ("x", "w", "omx", "opx", "logw", "bary")
    out: Dict[str, Optional[np.ndarray]] = {name: np.empty(n) for name in names}
    if not weights:
        out["w"] = None
    status = library().gauss_jacobi_ends_c(
        n, a, b, ENDS[ends], *(_pointer(out[name]) for name in names)
    )
    return status, out


def _gap(est: np.ndarray, high: np.ndarray, low: np.ndarray) -> np.ndarray:
    return np.abs((est - high) - low)


def _worst(values: np.ndarray) -> float:
    if values.size == 0:
        return 0.0
    if not np.all(np.isfinite(values)):
        return math.inf
    return float(np.max(values))


def _relative(est: np.ndarray, high: np.ndarray, low: np.ndarray) -> float:
    """Largest relative error. A reference of zero has to be met exactly."""
    zero = high == 0.0
    if np.any(est[zero] != 0.0):
        return math.inf
    return _worst(_gap(est, high, low)[~zero] / np.abs(high[~zero]))


def node_errors(x: np.ndarray, ref) -> Dict[str, float]:
    middle = ref.x_hi == 0.0
    gap = _gap(x, ref.x_hi, ref.x_lo)
    return {
        "node_abs": _worst(gap),
        "node_rel": _worst(gap[~middle] / np.abs(ref.x_hi[~middle])),
    }


def end_error(omx: np.ndarray, opx: np.ndarray, ref) -> float:
    return max(
        _relative(omx, ref.omx_hi, ref.omx_lo), _relative(opx, ref.opx_hi, ref.opx_lo)
    )


def weight_errors(w: np.ndarray, ref) -> Dict[str, float]:
    normal = ref.w_exp > -1022
    # Weights on the scale of the largest, so that none of them overflows.
    top = int(np.max(ref.w_exp))
    high = np.ldexp(ref.w_hi, ref.w_exp - top)
    gap = _gap(np.ldexp(w, -top), high, np.ldexp(ref.w_lo, ref.w_exp - top))
    # A wrong tiny weight can be more than the binary64 range too large.
    shift = np.where(normal, ref.w_exp, 0).astype(np.int64)
    with np.errstate(over="ignore"):
        rel = _gap(np.ldexp(w, -shift), ref.w_hi, ref.w_lo) / ref.w_hi
    return {
        "weight_rel": _worst(rel[normal]),
        "weight_peak": _worst(gap[normal]) / float(np.max(high)),
    }


def barycentric_error(weights: np.ndarray, ref) -> float:
    """Against ``1 / prod (x_j - x_k)`` over the largest magnitude, in 160 bits."""
    import gmpy2

    def pair(high: np.ndarray, low: np.ndarray) -> List:
        return [gmpy2.mpfr(float(h)) + float(v) for h, v in zip(high, low)]

    with gmpy2.context(precision=160):
        x = pair(ref.x_hi, ref.x_lo)
        omx = pair(ref.omx_hi, ref.omx_lo)
        opx = pair(ref.opx_hi, ref.opx_lo)

        def difference(j: int, k: int):
            # Two nodes near the same end differ by their distances to it.
            if x[j] > 0 and x[k] > 0:
                return omx[k] - omx[j]
            if x[j] < 0 and x[k] < 0:
                return opx[j] - opx[k]
            return x[j] - x[k]

        inverse = []
        for j in range(len(x)):
            product = gmpy2.mpfr(1)
            for k in range(len(x)):
                if k != j:
                    product *= difference(j, k)
            inverse.append(product)
        least = min(abs(v) for v in inverse)
        return max(
            float(abs(float(w) * v / least - 1)) for w, v in zip(weights, inverse)
        )


def method_row(n: int, a: float, b: float, method: str, ref) -> Row:
    status, x, w = rule(n, a, b, method)
    row: Row = dict(method=method, n=n, alpha=a, beta=b, status=status)
    if status == 0:
        row.update(node_errors(x, ref))
        row["end_rel"] = end_error(1.0 - x, 1.0 + x, ref)
        row.update(weight_errors(w, ref))
        row["under"] = int(np.count_nonzero(ref.w_exp <= -1022))
    return row


def ends_row(n: int, a: float, b: float, ends: str, ref) -> Row:
    status, out = ends_rule(n, a, b, ends)
    row: Row = dict(method="ends", ends=ends, n=n, alpha=a, beta=b, status=status)
    if status == ERR_BOUNDS:
        # The logarithms are defined when the weights are above the range.
        again, out = ends_rule(n, a, b, ends, weights=False)
        if again != 0:
            return row
    elif status != 0:
        return row
    row.update(node_errors(out["x"], ref))
    row["end_rel"] = end_error(out["omx"], out["opx"], ref)
    if out["w"] is not None:
        row.update(weight_errors(out["w"], ref))
    gap = _gap(out["logw"], ref.logw_hi, ref.logw_lo)
    row["log_rel"] = _worst(gap / np.maximum(1.0, np.abs(ref.logw_hi)))
    if n <= BARY_MAX:
        row["bary_rel"] = barycentric_error(out["bary"], ref)
    row["under"] = int(np.count_nonzero(ref.w_exp <= -1022))
    return row


def applies(method: str, n: int, a: float, b: float) -> bool:
    if method == "gw":
        return n <= GW_MAX
    if method == "bogaert":
        return n >= BOGAERT_MIN and a == 0.0 and b == 0.0
    return True


def run_cell(
    n: int, a: float, b: float, methods: Sequence[str], cache: Optional[Path] = None
) -> List[Row]:
    """The rows of all methods for one order and one pair of exponents."""
    from reference_rule import load_reference

    ref = load_reference(n, a, b, "none", cache)
    rows = [
        method_row(n, a, b, method, ref)
        for method in methods
        if method != "ends" and applies(method, n, a, b)
    ]
    if "ends" in methods:
        for ends in ENDS:
            if ends == "both" and n < 2:
                continue
            if ends != "none":
                ref = load_reference(n, a, b, ends, cache)
            rows.append(ends_row(n, a, b, ends, ref))
    return rows


def run(
    npts: Sequence[int],
    pairs: Sequence[Tuple[float, float]],
    methods: Sequence[str],
    cache: Optional[Path],
    processes: int,
) -> List[Row]:
    cells = [(n, a, b) for n in npts for a, b in pairs]
    found: Dict[Tuple[int, float, float], List[Row]] = {}
    # Largest orders first, so that the pool ends evenly.
    order = sorted(cells, key=lambda c: -c[0])
    with ProcessPoolExecutor(processes) as pool:
        jobs = {pool.submit(run_cell, *c, methods, cache): c for c in order}
        for job in as_completed(jobs):
            found[jobs[job]] = job.result()
    return [row for cell in cells for row in found[cell]]


def _text(name: str, value: object) -> str:
    if value is None or (name == "under" and value == 0):
        return ""
    if name in METRICS:
        return f"{value:.1e}"
    if isinstance(value, float):
        return repr(value)
    return str(value)


def write_csv(rows: Sequence[Row], path: Path) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(FIELDS)
        for row in rows:
            writer.writerow([_text(name, row.get(name)) for name in FIELDS])


def read_csv(path: Path) -> List[Row]:
    with path.open(newline="") as handle:
        rows: List[Row] = [dict(row) for row in csv.DictReader(handle)]
    for row in rows:
        row["n"] = int(row["n"])
        row["status"] = int(row["status"])
        for name in ("alpha", "beta"):
            row[name] = float(row[name])
        for name in METRICS:
            row[name] = float(row[name]) if row[name] else None
    return rows


def _largest(rows: Sequence[Row], name: str) -> str:
    values = [row[name] for row in rows if row[name] is not None]
    return f"{max(values):.1e}" if values else ""


def _org(header: Sequence[str], body: Sequence[Sequence[str]]) -> List[str]:
    """An aligned Org table."""
    widths = [max(len(line[i]) for line in (header, *body)) for i in range(len(header))]

    def join(cells: Sequence[str]) -> str:
        return "| " + " | ".join(c.ljust(w) for c, w in zip(cells, widths)) + " |"

    rule_line = "|" + "+".join("-" * (w + 2) for w in widths) + "|"
    return [join(header), rule_line, *(join(line) for line in body)]


def summary(rows: Sequence[Row]) -> List[str]:
    """Lines of the Org tables: the methods by order, then the outputs by ends."""
    methods = [m for m in METHODS if m != "ends"]
    lines: List[str] = []
    for name, title in RULE_TABLES:
        body = []
        for method in methods:
            cells = [f"={method}="]
            for low, high in RANGES:
                chosen = [
                    row
                    for row in rows
                    if row["method"] == method and low <= row["n"] <= high
                ]
                cells.append(_largest(chosen, name))
            body.append(cells)
        header = [
            "Method",
            *(
                f"{'n = ' if i == 0 else ''}{low} to {high}"
                for i, (low, high) in enumerate(RANGES)
            ),
        ]
        lines += [f"{title}:", "", *_org(header, body), ""]
    body = []
    for ends in ENDS:
        chosen = [r for r in rows if r["method"] == "ends" and r["ends"] == ends]
        body.append(
            [f"={ends}=", *(_largest(chosen, name) for name, _ in ENDS_COLUMNS)]
        )
    header = ["Fixed ends", *(title for _, title in ENDS_COLUMNS)]
    lines += ["Largest relative error of each output:", "", *_org(header, body)]
    return lines


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    task = parser.add_mutually_exclusive_group(required=True)
    task.add_argument("--csv", type=Path, help="measure, and write this file")
    task.add_argument("--summary", type=Path, help="print the tables of this file")
    parser.add_argument("--cache", type=Path, help="directory of stored references")
    parser.add_argument("--processes", type=int, default=1)
    parser.add_argument("--npts", type=int, nargs="+", default=list(NPTS))
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    args = parser.parse_args(argv)
    if args.summary is not None:
        print("\n".join(summary(read_csv(args.summary))))
        return 0
    rows = run(args.npts, PAIRS, args.methods, args.cache, args.processes)
    write_csv(rows, args.csv)
    failed = sum(row["status"] not in (0, ERR_BOUNDS) for row in rows)
    print(f"{len(rows)} rules, {failed} without a result")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
