# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Tests for C ABI Python binding vs Fortran-consistent C rule entry."""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

# Prefer interfaces/PyInterface on path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "interfaces" / "PyInterface"))

# Library must be available
if "GJP_CINTERP" not in os.environ:
    for cand in (ROOT / "bbdir").rglob("libgjp_cinterp.so"):
        os.environ["GJP_CINTERP"] = str(cand)
        break

pytest.importorskip("gauss_jacobi_quad")
import gauss_jacobi_quad as _gjq  # noqa: E402

GJP_ERR_BOGAERT_AB = _gjq.GJP_ERR_BOGAERT_AB
GaussJacobiError = _gjq.GaussJacobiError
gauss_jacobi = _gjq.gauss_jacobi
gauss_jacobi_scale = _gjq.gauss_jacobi_scale
GJP_ERR_BOUNDS = _gjq.GJP_ERR_BOUNDS


def test_auto_legendre_matches_bogaert():
    x_a, w_a = gauss_jacobi(32, 0.0, 0.0, method=None)
    x_b, w_b = gauss_jacobi(32, 0.0, 0.0, method="bogaert")
    assert x_a.shape == (32,)
    assert np.allclose(x_a, x_b, atol=0.0)
    assert np.allclose(w_a, w_b, atol=0.0)
    assert np.all(w_a > 0)
    assert np.all(np.diff(x_a) > 0)


def test_glr_matches_algo665():
    x_g, w_g = gauss_jacobi(40, 0.5, 0.5, method="glr")
    x_r, w_r = gauss_jacobi(40, 0.5, 0.5, method="algo665")
    assert np.allclose(x_g, x_r, atol=1e-12)
    assert np.allclose(w_g, w_r, atol=1e-11)


def test_sturm_matches_algo665():
    x_s, w_s = gauss_jacobi(40, 0.5, 0.5, method="sturm")
    x_r, w_r = gauss_jacobi(40, 0.5, 0.5, method="algo665")
    assert np.allclose(x_s, x_r, atol=1e-12)
    assert np.allclose(w_s, w_r, atol=1e-11)


def test_bogaert_non_legendre_raises():
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi(32, 0.5, 0.0, method="bogaert")
    assert ei.value.status == GJP_ERR_BOGAERT_AB


def test_rule_rejects_nonfinite_and_null_pointers():
    """C ABI rejects NaN/Inf alpha/beta and NULL buffers without crashing."""
    import ctypes
    import subprocess

    for bad in (math.nan, math.inf, -math.inf):
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi(8, bad, 0.0, method="auto")
        assert ei.value.status == _gjq.GJP_ERR_ALPHA
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi(8, 0.0, bad, method="rec")
        assert ei.value.status == _gjq.GJP_ERR_BETA

    lib_path = os.environ.get("GJP_CINTERP")
    if lib_path and Path(lib_path).is_file():
        raw = ctypes.CDLL(lib_path)
        raw.gauss_jacobi_rule_c.argtypes = [
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_char_p,
        ]
        raw.gauss_jacobi_rule_c.restype = ctypes.c_int
        null_ptr = ctypes.POINTER(ctypes.c_double)()
        buf = (ctypes.c_double * 4)(1.0, 2.0, 3.0, 4.0)
        assert (
            raw.gauss_jacobi_rule_c(4, 0.0, 0.0, null_ptr, buf, b"auto")
            == _gjq.GJP_ERR_NPTS
        )
        assert (
            raw.gauss_jacobi_rule_c(4, 0.0, 0.0, buf, null_ptr, b"auto")
            == _gjq.GJP_ERR_NPTS
        )

        # Legacy gauss_jacobi_c must exit cleanly (status 1, not SIGSEGV) on NULL
        # pointers.
        probe = (
            "import ctypes; "
            f"lib = ctypes.CDLL({lib_path!r}); "
            "lib.gauss_jacobi_c.argtypes = [ctypes.c_void_p]*6; "
            "lib.gauss_jacobi_c.restype = None; "
            "lib.gauss_jacobi_c(None, None, None, None, None, b'auto')"
        )
        res = subprocess.run(
            [sys.executable, "-c", probe], capture_output=True, text=True
        )
        assert (
            res.returncode == 1
        ), f"expected clean exit(1), got rc={res.returncode} stderr={res.stderr}"
        assert "null pointer" in res.stderr.lower()


def test_status_texts_match_the_library():
    """The table of the loader is a copy of gjp_status_string."""
    lib = _gjq._lib_api()
    for status, text in _gjq._STATUS_MSG.items():
        assert lib.gjp_status_string(status).decode() == text
    assert lib.gjp_status_string(max(_gjq._STATUS_MSG) + 1) == b"unknown status"


def test_radau_closed_form():
    """Three-point Radau rules for the Legendre weight, with every output.

    The closed forms round at most four times. The relative error of a weight is
    an absolute error of its logarithm.
    """
    s = math.sqrt(6.0)
    tol = 4.0 * np.finfo(float).eps
    nodes = np.array([-1.0, (1.0 - s) / 5.0, (1.0 + s) / 5.0])
    weights = np.array([2.0 / 9.0, (16.0 + s) / 18.0, (16.0 - s) / 18.0])
    minus = np.array([2.0, (4.0 + s) / 5.0, (4.0 - s) / 5.0])
    plus = np.array([0.0, (6.0 - s) / 5.0, (6.0 + s) / 5.0])
    bary = np.array([2.0 * (s - 1.0) / 5.0, -1.0, (7.0 - 2.0 * s) / 5.0])

    left = _gjq.gauss_jacobi_ends(3, 0.0, 0.0, "left")
    right = _gjq.gauss_jacobi_ends(3, 0.0, 0.0, "right")
    for got, want in (
        (left.nodes, nodes),
        (left.weights, weights),
        (left.one_minus_x, minus),
        (left.one_plus_x, plus),
        (left.barycentric_weights, bary),
        (right.nodes, -nodes[::-1]),
        (right.weights, weights[::-1]),
        (right.one_minus_x, plus[::-1]),
        (right.one_plus_x, minus[::-1]),
        (right.barycentric_weights, bary[::-1]),
    ):
        np.testing.assert_allclose(got, want, rtol=tol, atol=0.0)
    np.testing.assert_allclose(left.log_weights, np.log(weights), rtol=0.0, atol=tol)

    for end, rule in (("left", left), ("right", right)):
        x, w = _gjq.gauss_radau(3, end=end)
        assert np.array_equal(x, rule.nodes) and np.array_equal(w, rule.weights)
    with pytest.raises(ValueError, match="left"):
        _gjq.gauss_radau(3, end="both")


def test_lobatto_methods_and_exponents():
    x, w = _gjq.gauss_lobatto(4)
    tol = 4.0 * np.finfo(float).eps
    s = math.sqrt(0.2)
    np.testing.assert_allclose(x, [-1.0, -s, s, 1.0], rtol=tol, atol=0.0)
    np.testing.assert_allclose(w, np.array([1.0, 5.0, 5.0, 1.0]) / 6.0, rtol=tol)
    xr, wr = _gjq.gauss_lobatto(4, method="algo665")
    np.testing.assert_allclose(xr, x, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(wr, w, rtol=1e-13)

    rule = _gjq.gauss_jacobi_ends(9, 0.5, -0.5, "both")
    x, w = _gjq.gauss_lobatto(9, 0.5, -0.5)
    assert np.array_equal(x, rule.nodes) and np.array_equal(w, rule.weights)
    with pytest.raises(ValueError, match="alpha = beta = 0"):
        _gjq.gauss_lobatto(9, 0.5, -0.5, method="gw")
    with pytest.raises(GaussJacobiError) as ei:
        _gjq.gauss_lobatto(1)
    assert ei.value.status == _gjq.GJP_ERR_NPTS
    with pytest.raises(GaussJacobiError) as ei:
        _gjq.gauss_lobatto(4, method="nope")
    assert ei.value.status == _gjq.GJP_ERR_METHOD


def test_ends_status_and_weights_out_of_range():
    for args, status in (
        ((0, 0.0, 0.0), _gjq.GJP_ERR_NPTS),
        ((2**32 + 2, 0.0, 0.0), _gjq.GJP_ERR_NPTS),
        ((1, 0.0, 0.0, "both"), _gjq.GJP_ERR_NPTS),
        ((3, -1.0, 0.0), _gjq.GJP_ERR_ALPHA),
        ((3, 0.0, math.nan), _gjq.GJP_ERR_BETA),
        ((3, 0.0, 0.0, "top"), _gjq.GJP_ERR_ENDS),
        ((3, 1e61, 0.0), GJP_ERR_BOUNDS),
        ((500, 0.0, 1400.0), GJP_ERR_BOUNDS),
    ):
        with pytest.raises(GaussJacobiError) as ei:
            _gjq.gauss_jacobi_ends(*args)
        assert ei.value.status == status, args
    rule = _gjq.gauss_jacobi_ends(500, 0.0, 1400.0, weights=False)
    assert rule.weights is None
    assert np.all(np.isfinite(rule.log_weights))
    assert rule.log_weights[-1] > math.log(sys.float_info.max)
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi(2**32 + 2, 0.0, 0.0)
    assert ei.value.status == _gjq.GJP_ERR_NPTS


def test_scale_polynomial_on_interval():
    """∫_0^3 (3-t)^1 t^2 t^3 dt = 729/14."""
    alpha, beta, a, b = 1.0, 2.0, 0.0, 3.0
    x, w = gauss_jacobi(8, alpha, beta, method="rec")
    xs, ws = gauss_jacobi_scale(x, w, alpha, beta, a, b)
    quad = float(np.dot(ws, xs**3))
    assert abs(quad - 729.0 / 14.0) < 1e-12
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, alpha, beta, b, a)
    assert ei.value.status == GJP_ERR_BOUNDS


def test_scale_huge_and_nonfinite():
    """Huge finite intervals stay finite; inf bounds and NaN parameters are errors."""
    x, w = gauss_jacobi(4, 0.0, 0.0, method="rec")
    for a, b in ((1.0e308, 1.7e308), (-1.0e308, 1.0e308)):
        xs, ws = gauss_jacobi_scale(x, w, 0.0, 0.0, a, b)
        assert np.all(np.isfinite(xs)) and np.all(np.isfinite(ws))
        assert np.all((xs > a) & (xs < b))
        assert np.all(ws > 0)
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, 0.0, 0.0, 0.0, np.inf)
    assert ei.value.status == GJP_ERR_BOUNDS
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, np.nan, 0.0, 0.0, 1.0)
    assert ei.value.status == _gjq.GJP_ERR_ALPHA
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, 0.0, np.nan, 0.0, 1.0)
    assert ei.value.status == _gjq.GJP_ERR_BETA


def test_scale_endpoints_and_weight_overflow():
    """Endpoints stay inside [a, b]. An overflowing weight product is status 7."""
    xs, _ws = gauss_jacobi_scale([-1.0], [1.0], 0.0, 0.0, 1.0, 1.0e16)
    assert xs[0] == 1.0
    xn = math.nextafter(-1.0, 0.0)
    xs, _ws = gauss_jacobi_scale([xn], [1.0], 0.0, 0.0, 1.0, 1.0e16)
    assert math.isfinite(xs[0]) and 1.0 < xs[0] < 1.0e16
    xs, _ws = gauss_jacobi_scale([-1.0], [1.0], 0.0, 0.0, 1.0e6, 1.0e20)
    assert xs[0] == 1.0e6
    hi = sys.float_info.max
    xs, _ws = gauss_jacobi_scale([1.0], [1.0], 0.0, 0.0, 1.0e308, hi)
    assert math.isfinite(xs[0]) and xs[0] == hi
    nodes = np.array([0.0])
    weights = np.array([2.0])
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(nodes, weights, 0.0, 0.0, -1.0e308, 1.0e308)
    assert ei.value.status == GJP_ERR_BOUNDS
    assert "non-finite scaled node or weight" in str(ei.value)
    assert nodes[0] == 0.0 and weights[0] == 2.0
    nodes = np.array([np.nan])
    weights = np.array([1.0])
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(nodes, weights, 0.0, 0.0, 0.0, 1.0)
    assert ei.value.status == GJP_ERR_BOUNDS
    assert "non-finite scaled node or weight" in str(ei.value)
    assert np.isnan(nodes[0]) and weights[0] == 1.0


def test_scale_cancelled_endpoints_and_weight_range():
    """Lease images inside (a, b) and a lone overflowing factor are not answers."""
    xs, _ws = gauss_jacobi_scale([-1.0], [0.0], 0.0, 0.0, -1.0, 1.0e16)
    assert xs[0] == -1.0
    xn = math.nextafter(-1.0, 0.0)
    xs, _ws = gauss_jacobi_scale([xn], [0.0], 0.0, 0.0, -1.0, 1.0e16)
    assert xs[0] < 0.0 and abs(float(xs[0]) + 0.44488848768742173) < 1e-15
    xs, _ws = gauss_jacobi_scale([1.0], [0.0], 0.0, 0.0, -1.0e16, 1.0)
    assert xs[0] == 1.0
    xp = math.nextafter(1.0, -1.0)
    xs, _ws = gauss_jacobi_scale([xp], [0.0], 0.0, 0.0, -1.0e16, 1.0)
    assert xs[0] > 0.0 and abs(float(xs[0]) - 0.44488848768742173) < 1e-15
    xs, _ws = gauss_jacobi_scale([-1.0], [0.0], 0.0, 0.0, -1.0e16, -1.0)
    assert xs[0] == -1.0e16
    xs, _ws = gauss_jacobi_scale([1.0], [0.0], 0.0, 0.0, -1.0e16, -1.0)
    assert xs[0] == -1.0
    xs, _ws = gauss_jacobi_scale([xn], [0.0], 0.0, 0.0, 0.0, 3.0)
    assert xs[0] == 1.6653345369377348e-16
    xs, _ws = gauss_jacobi_scale([1.0], [0.0], 0.0, 0.0, -1.0e308, 1.0)
    assert xs[0] == 1.0
    _x, w = gauss_jacobi(4, 1022.0, 0.0, method="rec")
    _xs, ws = gauss_jacobi_scale(_x, w, 1022.0, 0.0, 0.0, 0.8)
    assert np.all(np.isfinite(ws)) and np.all(ws > 1.0e-120) and np.all(ws < 1.0e-80)
    x, w = gauss_jacobi(8, 0.0, 0.0, method="rec")
    _xs, ws = gauss_jacobi_scale(x, w, 1023.0, 0.0, -2.0, 2.0)
    assert np.all(np.isfinite(ws)) and np.all(ws > 1.0e300)
    tiny = float(np.nextafter(0.0, 1.0))
    _xs, ws = gauss_jacobi_scale([0.0], [1.0], -0.25, -0.25, 0.0, tiny)
    assert math.isfinite(float(ws[0])) and 1.0e-170 < float(ws[0]) < 1.0e-150
    _xs, ws = gauss_jacobi_scale([0.0], [1.0], -0.9, -0.9, 0.0, tiny)
    assert math.isfinite(float(ws[0])) and float(ws[0]) > 1.0e250


def test_scale_rejects_length_outside_c_int(monkeypatch):
    """Lengths that do not fit in c_int raise before the call."""

    class _Wide:
        ndim = 1
        shape = (2**32 + 2,)
        size = 2**32 + 2

        @property
        def ctypes(self):
            raise AssertionError("c_int call should not run")

    monkeypatch.setattr(_gjq.np, "array", lambda *a, **k: _Wide())
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale([0.0, 1.0], [1.0, 1.0], 0.0, 0.0, 0.0, 1.0)
    assert ei.value.status == _gjq.GJP_ERR_NPTS
