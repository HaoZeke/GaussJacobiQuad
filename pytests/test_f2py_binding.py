# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""The f2py binding, built from gjquadpy.pyf as the bindings page describes.

Closed forms check the arguments and their order. The ctypes loader calls the same
library, so every array must also equal its result bit for bit.
"""

from __future__ import annotations

import importlib.util
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "interfaces" / "PyInterface"))

import gauss_jacobi_quad as ctypes_api  # noqa: E402

METHODS = ("auto", "gst", "rec", "gw", "algo665", "algo665_dc", "sturm", "glr")


@pytest.fixture(scope="module")
def f2py_module(tmp_path_factory):
    if shutil.which("meson") is None:
        pytest.skip("f2py -c needs meson")
    library = Path(ctypes_api._lib_api()._name).resolve()
    build = tmp_path_factory.mktemp("gjquadpy")
    env = dict(os.environ)
    env["LDFLAGS"] = f"-Wl,-rpath,{library.parent} {env.get('LDFLAGS', '')}"
    command = [sys.executable, "-m", "numpy.f2py", "-c", "--backend", "meson"]
    command += [str(ROOT / "interfaces" / "PyInterface" / "gjquadpy.pyf")]
    command += [f"-I{ROOT / 'interfaces' / 'CInterface'}", f"-L{library.parent}"]
    command += ["-lgjp_cinterp"]
    done = subprocess.run(command, cwd=build, env=env, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    built = next(build.glob("gjquadpy*.so"))
    spec = importlib.util.spec_from_file_location("gjquadpy", built)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def assert_same(got, expected):
    assert len(got) == len(expected)
    for one, other in zip(got, expected):
        assert one.dtype == np.float64
        assert np.array_equal(one, other)


def test_signatures(f2py_module):
    first = {
        name: getattr(f2py_module, name).__doc__.splitlines()[0]
        for name in dir(f2py_module)
        if name.startswith("gauss_")
    }
    assert first == {
        "gauss_jacobi_rule": "x,wts = gauss_jacobi_rule(npts,alpha,beta,[method])",
        "gauss_lobatto_rule": "x,wts = gauss_lobatto_rule(npts,[method])",
        "gauss_jacobi_ends": (
            "x,wts,one_minus_x,one_plus_x,log_wts,bary_wts = "
            "gauss_jacobi_ends(npts,alpha,beta,[ends,weights])"
        ),
        "gauss_jacobi_scale": (
            "x,wts = gauss_jacobi_scale(alpha,beta,a,b,x,wts,"
            "[overwrite_x,overwrite_wts])"
        ),
    }


def test_chebyshev_and_unequal_exponents(f2py_module):
    x, wts = f2py_module.gauss_jacobi_rule(7, -0.5, -0.5)
    # np.pi, the product and the quotient round, so the argument of cos is off by up
    # to 3 * 2^-53 * pi. cos and x add 2^-53 each.
    k = np.arange(7, 0, -1)
    exact = np.cos((2 * k - 1) * np.pi / 14)
    assert np.allclose(x, exact, rtol=0, atol=(3 * np.pi + 2) * 2.0**-53)
    assert np.allclose(wts, np.pi / 7, rtol=2.0**-51, atol=0)
    # One node: the mean of x and the integral of (1-x)^2 (1+x).
    x, wts = f2py_module.gauss_jacobi_rule(1, 2.0, 1.0)
    assert x[0] == -0.2
    assert wts[0] == pytest.approx(4.0 / 3.0, rel=2.0**-52)


def test_lobatto_closed_form(f2py_module):
    x, wts = f2py_module.gauss_lobatto_rule(3)
    assert np.array_equal(x, [-1.0, 0.0, 1.0])
    assert np.allclose(wts, [1 / 3, 4 / 3, 1 / 3], rtol=2.0**-52, atol=0)


@pytest.mark.parametrize("method", METHODS)
def test_rule_matches_ctypes(f2py_module, method):
    for n, alpha, beta in ((1, 0.0, 0.0), (5, 0.5, -0.5), (32, 2.0, 7.0)):
        assert_same(
            f2py_module.gauss_jacobi_rule(n, alpha, beta, method),
            ctypes_api.gauss_jacobi(n, alpha, beta, method=method),
        )
    assert_same(
        f2py_module.gauss_lobatto_rule(12, method=method),
        ctypes_api.gauss_lobatto(12, method=method),
    )


def test_bogaert_and_default_method(f2py_module):
    assert_same(
        f2py_module.gauss_jacobi_rule(40, 0.0, 0.0, "bogaert"),
        ctypes_api.gauss_jacobi(40, 0.0, 0.0, method="bogaert"),
    )
    auto = ctypes_api.gauss_jacobi(40, 0.0, 0.0)
    assert_same(f2py_module.gauss_jacobi_rule(40, 0.0, 0.0), auto)
    assert_same(f2py_module.gauss_jacobi_rule(40, 0.0, 0.0, method=None), auto)


@pytest.mark.parametrize("ends", ("none", "left", "right", "both"))
def test_ends_match_ctypes(f2py_module, ends):
    got = f2py_module.gauss_jacobi_ends(9, 0.5, -0.25, ends)
    assert_same(got, ctypes_api.gauss_jacobi_ends(9, 0.5, -0.25, ends))
    x, _, one_minus_x, one_plus_x, _, _ = got
    assert (x[0] == -1.0 and one_plus_x[0] == 0.0) == (ends in ("left", "both"))
    assert (x[-1] == 1.0 and one_minus_x[-1] == 0.0) == (ends in ("right", "both"))


def test_weights_beyond_float64(f2py_module):
    # The integral of (1-x)^2000 is 2^2001/2001.
    with pytest.raises(ValueError) as caught:
        f2py_module.gauss_jacobi_ends(3, 2000.0, 0.0)
    assert caught.value.status == ctypes_api.GJP_ERR_BOUNDS
    x, wts, _, _, log_wts, _ = f2py_module.gauss_jacobi_ends(3, 2000.0, 0.0, weights=0)
    assert np.all(np.isnan(wts))
    total = np.log(np.sum(np.exp(log_wts - log_wts.max()))) + log_wts.max()
    assert total == pytest.approx(2001 * math.log(2.0) - math.log(2001.0), rel=1e-15)
    expected = ctypes_api.gauss_jacobi_ends(3, 2000.0, 0.0, weights=False)
    assert np.array_equal(x, expected.nodes)
    assert np.array_equal(log_wts, expected.log_weights)


def test_scale_copies_its_arguments(f2py_module):
    x, wts = f2py_module.gauss_jacobi_rule(6, 0.5, 1.5)
    kept = x.copy(), wts.copy()
    got = f2py_module.gauss_jacobi_scale(0.5, 1.5, 2.0, 5.0, x, wts)
    assert_same(got, ctypes_api.gauss_jacobi_scale(x, wts, 0.5, 1.5, 2.0, 5.0))
    assert_same((x, wts), kept)
    # The integral of (3-t) t^2 on [0, 3] from the rule with one node.
    x, wts = f2py_module.gauss_jacobi_rule(1, 1.0, 2.0)
    t, w = f2py_module.gauss_jacobi_scale(1.0, 2.0, 0.0, 3.0, x, wts)
    assert t[0] == pytest.approx(1.8, rel=2.0**-52)
    assert w[0] == pytest.approx(27.0 / 4.0, rel=2.0**-51)
    # Any sequence of numbers will do, of one length.
    assert_same(
        f2py_module.gauss_jacobi_scale(0.0, 0.0, 0.0, 2.0, [0], [2]),
        (np.array([1.0]), np.array([2.0])),
    )
    # f2py compares the lengths and rejects empty arrays before the call.
    for nodes, weights in (([0.0], [1.0, 1.0]), ([-0.5, 0.5], [2.0]), ([], [])):
        with pytest.raises(ValueError):
            f2py_module.gauss_jacobi_scale(0.0, 0.0, 0.0, 2.0, nodes, weights)


@pytest.mark.parametrize(
    "status, name, args",
    [
        (1, "gauss_jacobi_rule", (0, 0.0, 0.0)),
        (1, "gauss_jacobi_rule", (-3, 0.0, 0.0)),
        (1, "gauss_lobatto_rule", (1,)),
        (1, "gauss_jacobi_ends", (1, 0.0, 0.0, "both")),
        (2, "gauss_jacobi_rule", (3, -1.0, 0.0)),
        (2, "gauss_jacobi_ends", (3, math.nan, 0.0)),
        (3, "gauss_jacobi_rule", (3, 0.0, math.inf)),
        (3, "gauss_jacobi_scale", (0.0, -1.0, 0.0, 1.0, [0.0], [2.0])),
        (4, "gauss_jacobi_rule", (3, 0.0, 0.0, "rec_caf")),
        (4, "gauss_lobatto_rule", (3, "newton")),
        (5, "gauss_jacobi_rule", (30, 1.0, 0.0, "bogaert")),
        (6, "gauss_jacobi_rule", (20, 0.0, 0.0, "bogaert")),
        (7, "gauss_jacobi_scale", (0.0, 0.0, 1.0, 1.0, [0.0], [2.0])),
        (8, "gauss_jacobi_ends", (3, 0.0, 0.0, "middle")),
    ],
)
def test_status_raises(f2py_module, status, name, args):
    with pytest.raises(ValueError) as caught:
        getattr(f2py_module, name)(*args)
    assert caught.value.status == status
    assert str(caught.value) == ctypes_api._STATUS_MSG[status]


def test_threads(f2py_module):
    """The library runs without the GIL, so calls overlap."""
    cases = [(n, 0.5 * (n % 5), 0.25 * (n % 3)) for n in range(1, 65)]
    serial = [f2py_module.gauss_jacobi_rule(*case) for case in cases]
    with ThreadPoolExecutor(8) as pool:
        parallel = list(pool.map(lambda c: f2py_module.gauss_jacobi_rule(*c), cases))
    for got, expected in zip(parallel, serial):
        assert_same(got, expected)
