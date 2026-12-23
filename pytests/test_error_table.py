# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""The 60-digit references, and the error table of the manual."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

if "GJP_CINTERP" not in os.environ:
    for pattern in ("libgjp_cinterp.so", "libgjp_cinterp.dylib"):
        found = next((ROOT / "bbdir").rglob(pattern), None)
        if found is not None:
            os.environ["GJP_CINTERP"] = str(found)
            break

from error_table import (  # noqa: E402
    ENDS,
    ERR_BOUNDS,
    METHODS,
    NPTS,
    PAIRS,
    applies,
    read_csv,
    run_cell,
    summary,
)

DATA = ROOT / "docs" / "error_table.csv"
MANUAL = ROOT / "docs" / "orgmode" / "howto" / "accuracy.org"
# Half a unit in the last place, relative to the value.
ROUNDING = 2.0**-53


@pytest.fixture
def gmpy2():
    """The multiple-precision library of the references, at 60 digits."""
    pytest.importorskip("scipy")
    module = pytest.importorskip("gmpy2")
    with module.context(precision=200):
        yield module


def _chebyshev_first(gmpy2, n):
    pi = gmpy2.const_pi()
    return [(-gmpy2.cos(pi * (2 * k - 1) / (2 * n)), pi / n) for k in range(1, n + 1)]


def _chebyshev_second(gmpy2, n):
    angles = [gmpy2.const_pi() * k / (n + 1) for k in range(1, n + 1)]
    weight = gmpy2.const_pi() / (n + 1)
    return [(-gmpy2.cos(t), weight * gmpy2.sin(t) ** 2) for t in angles]


def _legendre_3(gmpy2, n):
    root = gmpy2.sqrt(gmpy2.mpfr(3) / 5)
    five, eight = gmpy2.mpfr(5) / 9, gmpy2.mpfr(8) / 9
    return [(-root, five), (gmpy2.mpfr(0), eight), (root, five)]


def _radau_2(gmpy2, n):
    return [(gmpy2.mpfr(-1), gmpy2.mpfr(1) / 2), (gmpy2.mpfr(1) / 3, gmpy2.mpfr(3) / 2)]


def _lobatto_4(gmpy2, n):
    root = 1 / gmpy2.sqrt(gmpy2.mpfr(5))
    outer, inner = gmpy2.mpfr(1) / 6, gmpy2.mpfr(5) / 6
    one = gmpy2.mpfr(1)
    return [(-one, outer), (-root, inner), (root, inner), (one, outer)]


@pytest.mark.parametrize(
    "n, alpha, beta, ends, closed_form",
    [
        (1, -0.5, -0.5, "none", _chebyshev_first),
        (12, -0.5, -0.5, "none", _chebyshev_first),
        (257, -0.5, -0.5, "none", _chebyshev_first),
        (12, 0.5, 0.5, "none", _chebyshev_second),
        (3, 0.0, 0.0, "none", _legendre_3),
        (2, 0.0, 0.0, "left", _radau_2),
        (4, 0.0, 0.0, "both", _lobatto_4),
    ],
)
def test_reference_matches_closed_form(gmpy2, n, alpha, beta, ends, closed_form):
    from reference_rule import compute_reference

    ref = compute_reference(n, alpha, beta, ends)
    rows = closed_form(gmpy2, n)
    assert len(ref.x_hi) == len(rows)
    for i, (node, weight) in enumerate(rows):
        x = gmpy2.mpfr(float(ref.x_hi[i])) + float(ref.x_lo[i])
        w = (gmpy2.mpfr(float(ref.w_hi[i])) + float(ref.w_lo[i])) * gmpy2.exp2(
            int(ref.w_exp[i])
        )
        # The reference keeps two binary64 numbers of each value.
        assert abs(x - node) <= 2.0**-105 * max(abs(node), 2.0**-60)
        assert abs(w - weight) <= 2.0**-105 * weight


@pytest.mark.parametrize(
    "n, alpha, beta",
    [(1, 0.5, -0.3), (7, -0.999999, 0.2), (20, 100.0, 0.0), (33, 0.0, 300.0)],
)
def test_accurate_methods_only_round(gmpy2, n, alpha, beta):
    rows = run_cell(n, alpha, beta, ("gst", "rec", "auto", "ends"))
    assert len(rows) == 3 + len(ENDS) - (n < 2)
    for row in rows:
        assert row["status"] == 0, row
        for name in ("node_rel", "weight_rel"):
            assert row[name] <= ROUNDING * (1.0 + 1e-6), (name, row)
        if row["method"] == "ends":
            assert row["end_rel"] <= ROUNDING * (1.0 + 1e-6), row
            assert row["log_rel"] <= 2.0 * ROUNDING, row
            assert row["bary_rel"] <= 1e-15, row


def test_table_covers_every_rule():
    rows = read_csv(DATA)
    expected = []
    for n in NPTS:
        for alpha, beta in PAIRS:
            for method in METHODS:
                if method == "ends":
                    names = [e for e in ENDS if e != "both" or n > 1]
                    expected += [(method, e, n, alpha, beta) for e in names]
                elif applies(method, n, alpha, beta):
                    expected.append((method, "", n, alpha, beta))
    found = [(r["method"], r["ends"], r["n"], r["alpha"], r["beta"]) for r in rows]
    assert found == expected
    assert {r["status"] for r in rows} <= {0, ERR_BOUNDS}
    for row in rows:
        assert row["node_rel"] is not None and np.isfinite(row["node_abs"]), row


def test_manual_shows_the_table():
    text = MANUAL.read_text(encoding="utf-8")
    assert "\n".join(summary(read_csv(DATA))) in text
