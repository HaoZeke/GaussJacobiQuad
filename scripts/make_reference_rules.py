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
"""Write the stored references the Fortran, C, Python and Rust tests read.

``test/data/reference_rules.csv`` holds selected nodes of the rules below, each
value rounded once to binary64 from the 60-digit rule of ``reference_rule.py``.
The library is not involved. Rules of at most eight nodes are complete. From a
longer one come the two nodes next to each end, the quarter point and the two
middle nodes.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import gmpy2
import numpy as np
from gmpy2 import mpfr

sys.path.insert(0, str(Path(__file__).resolve().parent))

from reference_rule import load_reference  # noqa: E402

TARGET = Path(__file__).resolve().parents[1] / "test" / "data" / "reference_rules.csv"
FIELDS = (
    "n",
    "alpha",
    "beta",
    "ends",
    "node",
    "x",
    "one_minus_x",
    "one_plus_x",
    "weight",
    "log_weight",
)
# As close to -1 as a parameter of the error table comes.
NEAR = -1.0 + 1e-10

GAUSS: Tuple[Tuple[int, float, float], ...] = (
    (1, 0.0, 0.0),
    (1, -0.9, 5.0),
    (2, 2.0, 0.0),
    (3, 50.0, 50.0),
    (4, 50.0, 50.0),
    (5, 0.0, 12.0),
    (5, NEAR, NEAR),
    (5, 1e9, 1e9),
    (8, -0.999999, -0.99999),
    (20, 50.0, -0.9),
    (21, 0.0, 0.0),
    (47, 0.0, 0.0),
    (48, 0.0, 0.0),
    (49, 0.0, 0.0),
    (64, NEAR, NEAR),
    (100, 0.0, 300.0),
    (101, 0.0, 0.0),
    (256, 512.0, 512.0),
    (257, -0.99, 0.3),
    (300, 1e16, 1e16),
    (500, 0.0, 1400.0),
    (512, 100.0, 100.0),
    (512, 128.0, 128.0),
    (512, 2000.0, 2000.0),
    (512, NEAR, NEAR),
    (1000, 0.0, 0.0),
    (1000, -0.9504, 500.0),
    (1000, 1000.0, -0.9989),
    (1200, -0.37, 400.0),
    (5000, 0.0, 300.0),
    (5000, 50.0, -0.9),
    (5000, -0.9, -0.9),
    (5000, -0.999999, 0.0),
    (10000, -0.5, 0.3),
)
FIXED: Tuple[Tuple[int, float, float], ...] = (
    (1, -0.9, 5.0),
    (2, 0.0, 0.0),
    (2, -0.5, 3.0),
    (3, 0.0, 0.0),
    (3, NEAR, NEAR),
    (8, 0.0, 0.0),
    (8, -0.9, 5.0),
    (64, 0.0, 0.0),
    (65, NEAR, NEAR),
    (100, 0.0, 300.0),
    (300, 1e9, 1e9),
    (1000, 0.0, 0.0),
    (1000, 2.0, -0.5),
)


def rules() -> List[Tuple[int, float, float, str]]:
    out = [(*rule, "none") for rule in GAUSS]
    for n, a, b in FIXED:
        for ends in ("left", "right", "both"):
            if n >= (2 if ends == "both" else 1):
                out.append((n, a, b, ends))
    return out


def picks(n: int) -> List[int]:
    """Node numbers, counted from 1."""
    if n <= 8:
        return list(range(1, n + 1))
    return [1, 2, n // 4, n // 2, n // 2 + 1, n - 1, n]


def once(high: float, low: float, shift: int = 0) -> float:
    """``(high + low) * 2**shift`` rounded once, also below the normal range."""
    context = gmpy2.get_context()
    context.precision = 200
    value = (mpfr(high) + mpfr(low)) * gmpy2.exp2(shift)
    with gmpy2.context(
        precision=53, emin=-1073, emax=1024, subnormalize=True
    ) as binary64:
        return float(binary64.plus(value))


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=TARGET)
    parser.add_argument("--cache", type=Path, help="directory of stored references")
    parser.add_argument("--processes", type=int, default=1)
    args = parser.parse_args(argv)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(FIELDS)
        for n, a, b, ends in rules():
            ref = load_reference(n, a, b, ends, args.cache, args.processes)
            assert np.all(ref.moments < 1e-60)
            for node in picks(n):
                i = node - 1
                values = (
                    once(ref.x_hi[i], ref.x_lo[i]),
                    once(ref.omx_hi[i], ref.omx_lo[i]),
                    once(ref.opx_hi[i], ref.opx_lo[i]),
                    once(ref.w_hi[i], ref.w_lo[i], int(ref.w_exp[i])),
                    once(ref.logw_hi[i], ref.logw_lo[i]),
                )
                writer.writerow(
                    [n, repr(a), repr(b), ends, node, *(repr(v) for v in values)]
                )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
