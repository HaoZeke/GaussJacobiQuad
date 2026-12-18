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
"""Comparative speed and accuracy benchmark: GaussJacobiQuad vs other codes.

Compares the shipped ``gauss_jacobi_quad`` CPython extension (backed by Fortran
kernels + rgsafemath certified SIMD/EFT primitives) against:
  - SciPy ``scipy.special.roots_legendre`` and ``scipy.special.roots_jacobi``
  - NumPy ``numpy.polynomial.legendre.leggauss``
  - SymPy ``sympy.integrals.quadrature.gauss_jacobi`` (small n)
  - Classical Golub-Welsch (``method="gw"`` / LAPACKE ``dsteqr``)

Measures:
  1. Gauss-Legendre wall-clock time across n = 16 .. 65536
  2. Optional C ABI ``gauss_jacobi_rule_c`` timings (``libgjp_cinterp``)
  3. General Gauss-Jacobi wall-clock time across mild and high (alpha, beta)
  4. Accuracy against 40-digit mpmath on stress regimes where SciPy loses digits
  5. Multi-threaded Python batch throughput (GIL release across worker threads)
  6. Exact interval scaling ``gauss_jacobi_scale`` vs naive float64 scaling

C ABI column: set ``GJP_CINTERP`` to ``libgjp_cinterp.so`` (or ``.dylib``), or
build ``bbdir/libgjp_cinterp.so``. A wheel-only install with no separate
library and no exported ``gauss_jacobi_rule_c`` prints ``--``.

Python transfer labels in ``bench_py_boxing``:
  - ``dlpack_np`` is ``gjq.gauss_jacobi`` (DLPack v1.0 into NumPy)
  - ``dlpack`` is ``gjq.gauss_jacobi_dlpack``
  - ``into`` is ``gjq.gauss_jacobi_into``
"""

from __future__ import annotations

import argparse
import concurrent.futures
import ctypes
import json
import math
import os
import platform
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Sequence, Tuple

import numpy as np


def time_median_us(
    fn: Callable[[], Any],
    *,
    min_repeats: int = 7,
    max_repeats: int = 31,
    min_total_s: float = 0.025,
) -> float:
    """Return median wall-clock duration in microseconds with adaptive repeats."""
    t0 = time.perf_counter_ns()
    fn()
    warm_us = (time.perf_counter_ns() - t0) / 1e3
    if warm_us >= 300_000.0:
        return warm_us
    t0 = time.perf_counter_ns()
    fn()
    first_us = (time.perf_counter_ns() - t0) / 1e3
    if first_us >= 150_000.0:
        return first_us
    if first_us >= 30_000.0:
        target_min = min(3, min_repeats)
        target_max = min(3, max_repeats)
    else:
        target_min = min_repeats
        target_max = max_repeats
    samples: List[float] = [first_us]
    t_start = time.perf_counter()
    for _ in range(target_max - 1):
        t0 = time.perf_counter_ns()
        fn()
        t1 = time.perf_counter_ns()
        samples.append((t1 - t0) / 1e3)
        if (
            len(samples) >= target_min
            and (time.perf_counter() - t_start) >= min_total_s
        ):
            break
    samples.sort()
    return samples[len(samples) // 2]


def mp_jacobi_p_dp(n: int, a_mp, b_mp, x_mp):
    """Evaluate P_n^{(a,b)}(x) and d/dx P_n^{(a,b)}(x) in mpmath."""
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


def mpmath_verify(
    x: np.ndarray, w: np.ndarray, n: int, alpha: float, beta: float, dps: int = 40
) -> Dict[str, Any]:
    """Check rule against 40-digit mpmath moments and exact sampled roots/weights."""
    import mpmath as mp

    x = np.asarray(x, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    if x.shape != (n,) or w.shape != (n,):
        return {
            "ok": False,
            "reason": "shape",
            "node_err": math.inf,
            "wt_err": math.inf,
            "mu0_err": math.inf,
        }
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(w))):
        return {
            "ok": False,
            "reason": "nonfinite",
            "node_err": math.inf,
            "wt_err": math.inf,
            "mu0_err": math.inf,
        }
    order = np.argsort(x)
    x = x[order]
    w = w[order]
    if np.any(w <= 0.0) or np.any(np.diff(x) <= 0.0) or x[0] <= -1.0 or x[-1] >= 1.0:
        return {
            "ok": False,
            "reason": "domain_or_sign",
            "node_err": math.inf,
            "wt_err": math.inf,
            "mu0_err": math.inf,
        }

    mp.mp.dps = dps
    a_mp = mp.mpf(alpha)
    b_mp = mp.mpf(beta)
    mu0 = (
        mp.power(2, a_mp + b_mp + 1)
        * mp.gamma(a_mp + 1)
        * mp.gamma(b_mp + 1)
        / mp.gamma(a_mp + b_mp + 2)
    )
    mu0_err = float(abs(mp.fsum([mp.mpf(float(wi)) for wi in w]) - mu0) / abs(mu0))
    C_mp = (
        mp.power(2, a_mp + b_mp + 1)
        * mp.gamma(n + a_mp + 1)
        * mp.gamma(n + b_mp + 1)
        / (mp.gamma(n + a_mp + b_mp + 1) * mp.factorial(n))
    )

    if n <= 32:
        sample_idx = list(range(n))
    else:
        sample_idx = sorted(
            {
                0,
                1,
                2,
                n // 8,
                n // 4,
                n // 2 - 1,
                n // 2,
                (3 * n) // 4,
                (7 * n) // 8,
                n - 3,
                n - 2,
                n - 1,
            }
        )

    max_node_err = 0.0
    max_wt_err = mu0_err
    w_peak = float(np.max(np.abs(w)))
    w_floor = max(1e-30, 1e-12 * w_peak)

    for idx in sample_idx:
        xi = mp.mpf(float(x[idx]))
        p, pp = mp_jacobi_p_dp(n, a_mp, b_mp, xi)
        if pp == 0:
            return {
                "ok": False,
                "reason": "zero_deriv",
                "node_err": math.inf,
                "wt_err": math.inf,
                "mu0_err": mu0_err,
            }
        dx = p / pp
        x_exact = xi - dx
        for _ in range(2):
            if abs(dx) > mp.mpf("1e-12"):
                p2, pp2 = mp_jacobi_p_dp(n, a_mp, b_mp, x_exact)
                if pp2 == 0:
                    break
                dx = p2 / pp2
                x_exact = x_exact - dx
        _, pp_ex = mp_jacobi_p_dp(n, a_mp, b_mp, x_exact)
        w_exact = C_mp / ((1 - x_exact * x_exact) * pp_ex * pp_ex)

        n_scale = max(abs(float(x_exact)), 1e-30)
        n_err = float(abs(xi - x_exact)) / n_scale
        w_scale = max(abs(float(w_exact)), w_floor)
        w_err = float(abs(mp.mpf(float(w[idx])) - w_exact)) / w_scale
        max_node_err = max(max_node_err, n_err)
        max_wt_err = max(max_wt_err, w_err)

    return {
        "ok": True,
        "reason": "ok",
        "node_err": max_node_err,
        "wt_err": max_wt_err,
        "mu0_err": mu0_err,
    }


def bench_legendre(ns: Sequence[int]) -> List[Dict[str, Any]]:
    import gauss_jacobi_quad as gjq
    from numpy.polynomial.legendre import leggauss
    from scipy.special import roots_jacobi, roots_legendre

    rows: List[Dict[str, Any]] = []
    for n in ns:
        row: Dict[str, Any] = {"n": n}
        row["gjq_auto_us"] = time_median_us(lambda n=n: gjq.gauss_jacobi(n, 0.0, 0.0))
        row["scipy_leg_us"] = time_median_us(lambda n=n: roots_legendre(n))
        if n <= 2048:
            row["scipy_jac_us"] = time_median_us(lambda n=n: roots_jacobi(n, 0.0, 0.0))
        if n <= 1024:
            row["numpy_leg_us"] = time_median_us(lambda n=n: leggauss(n))
            row["gjq_gw_us"] = time_median_us(
                lambda n=n: gjq.gauss_jacobi(n, 0.0, 0.0, method="gw")
            )
        rows.append(row)
    return rows


_CINTERP_NAMES = ("libgjp_cinterp.so", "libgjp_cinterp.dylib")


def _bind_cinterp(path: Path) -> ctypes.CDLL | None:
    """Load path and bind gauss_jacobi_rule_c, or return None if it is not exported."""
    try:
        lib = ctypes.CDLL(str(path))
        fn = lib.gauss_jacobi_rule_c
        fn.argtypes = [
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_char_p,
        ]
        fn.restype = ctypes.c_int
    except (OSError, AttributeError):
        return None
    return lib


def _core_shared_candidates() -> List[Path]:
    """Installed _core shared library paths. Used only when the C ABI symbol is exported."""
    try:
        import gauss_jacobi_quad._core as core
    except Exception:
        return []
    found: List[Path] = []
    for attr in ("libgjp_cinterp", "cinterp_path", "__cinterp__"):
        raw = getattr(core, attr, None)
        if isinstance(raw, (str, os.PathLike)) and str(raw):
            found.append(Path(os.fspath(raw)))
    raw_file = getattr(core, "__file__", None)
    if isinstance(raw_file, str) and raw_file:
        found.append(Path(raw_file))
    return found


def load_libgjp_cinterp() -> tuple[ctypes.CDLL, str] | None:
    """Find libgjp_cinterp and bind gauss_jacobi_rule_c.

    Order: ``GJP_CINTERP``, ``bbdir/libgjp_cinterp.{so,dylib}`` (meson may nest
    the file), then ``_core``'s installed shared library if that object exports
    ``gauss_jacobi_rule_c``. Returns None when only a Python wheel is installed
    and the extension does not export the C symbol.
    """
    candidates: List[Path] = []
    env = os.environ.get("GJP_CINTERP")
    if env:
        candidates.append(Path(env))
    root = Path(__file__).resolve().parents[1]
    for base in (root / "bbdir", Path.cwd() / "bbdir"):
        for name in _CINTERP_NAMES:
            candidates.append(base / name)
        if base.is_dir():
            for name in _CINTERP_NAMES:
                candidates.extend(p for p in base.rglob(name) if p.is_file())
    candidates.extend(_core_shared_candidates())

    seen: set[str] = set()
    for path in candidates:
        if not path.is_file():
            continue
        try:
            key = str(path.resolve())
        except OSError:
            key = str(path)
        if key in seen:
            continue
        seen.add(key)
        lib = _bind_cinterp(path)
        if lib is not None:
            return lib, key
    return None


def _time_c_rule(lib: ctypes.CDLL, n: int, alpha: float, beta: float) -> float:
    """Time one gauss_jacobi_rule_c call into preallocated ctypes double arrays."""
    buf_x = (ctypes.c_double * n)()
    buf_w = (ctypes.c_double * n)()
    status = lib.gauss_jacobi_rule_c(
        int(n), float(alpha), float(beta), buf_x, buf_w, b""
    )
    if status != 0:
        raise RuntimeError(
            f"gauss_jacobi_rule_c status {status} (n={n}, alpha={alpha}, beta={beta})"
        )

    def run() -> None:
        lib.gauss_jacobi_rule_c(int(n), float(alpha), float(beta), buf_x, buf_w, b"")

    return time_median_us(run)


def bench_c_abi(
    lib: ctypes.CDLL,
    leg_ns: Sequence[int],
    jac_case: Tuple[int, float, float] = (65536, 0.5, 0.5),
) -> Dict[str, Any]:
    """Direct C ABI medians for the Legendre n grid and one large Jacobi rule."""
    legendre = [
        {"n": int(n), "c_abi_us": _time_c_rule(lib, int(n), 0.0, 0.0)} for n in leg_ns
    ]
    jn, ja, jb = jac_case
    return {
        "legendre": legendre,
        "jacobi": {
            "n": int(jn),
            "alpha": float(ja),
            "beta": float(jb),
            "c_abi_us": _time_c_rule(lib, int(jn), float(ja), float(jb)),
        },
    }


def bench_jacobi(
    cases: Sequence[Tuple[int, float, float]],
) -> List[Dict[str, Any]]:
    import gauss_jacobi_quad as gjq
    from scipy.special import roots_jacobi

    rows: List[Dict[str, Any]] = []
    for n, alpha, beta in cases:
        row: Dict[str, Any] = {"n": n, "alpha": alpha, "beta": beta}
        row["gjq_auto_us"] = time_median_us(
            lambda n=n, a=alpha, b=beta: gjq.gauss_jacobi(n, a, b)
        )
        if n <= 1024:
            row["gjq_gw_us"] = time_median_us(
                lambda n=n, a=alpha, b=beta: gjq.gauss_jacobi(n, a, b, method="gw")
            )
        if n <= 2048:
            try:
                t0 = time.perf_counter_ns()
                xs, ws = roots_jacobi(n, alpha, beta)
                first_us = (time.perf_counter_ns() - t0) / 1e3
                if np.all(np.isfinite(xs)) and np.all(np.isfinite(ws)):
                    if first_us >= 150_000.0:
                        row["scipy_jac_us"] = first_us
                    else:
                        row["scipy_jac_us"] = time_median_us(
                            lambda n=n, a=alpha, b=beta: roots_jacobi(n, a, b)
                        )
                else:
                    row["scipy_jac_us"] = None
            except Exception:
                row["scipy_jac_us"] = None
        else:
            row["scipy_jac_us"] = None
        rows.append(row)
    return rows


def bench_sympy_small() -> List[Dict[str, Any]]:
    import gauss_jacobi_quad as gjq
    from sympy.integrals.quadrature import gauss_jacobi as sp_gauss_jacobi

    rows: List[Dict[str, Any]] = []
    for n, alpha, beta in ((16, 0.0, 0.0), (32, 0.0, 0.0), (32, 1.0, 2.0)):
        t_gjq = time_median_us(lambda n=n, a=alpha, b=beta: gjq.gauss_jacobi(n, a, b))
        t_sympy = time_median_us(
            lambda n=n, a=alpha, b=beta: sp_gauss_jacobi(n, int(a), int(b), 16),
            min_repeats=3,
            max_repeats=5,
            min_total_s=0.05,
        )
        rows.append(
            {
                "n": n,
                "alpha": alpha,
                "beta": beta,
                "gjq_auto_us": t_gjq,
                "sympy_us": t_sympy,
                "speedup": t_sympy / t_gjq,
            }
        )
    return rows


def bench_accuracy_stress(
    cases: Sequence[Tuple[int, float, float]],
) -> List[Dict[str, Any]]:
    import gauss_jacobi_quad as gjq
    from scipy.special import roots_jacobi

    rows: List[Dict[str, Any]] = []
    for n, alpha, beta in cases:
        xg, wg = gjq.gauss_jacobi(n, alpha, beta)
        res_g = mpmath_verify(xg, wg, n, alpha, beta)
        try:
            xs, ws = roots_jacobi(n, alpha, beta)
            res_s = mpmath_verify(xs, ws, n, alpha, beta)
        except Exception as exc:
            res_s = {
                "ok": False,
                "reason": type(exc).__name__,
                "node_err": math.inf,
                "wt_err": math.inf,
                "mu0_err": math.inf,
            }
        rows.append(
            {
                "n": n,
                "alpha": alpha,
                "beta": beta,
                "gjq": res_g,
                "scipy": res_s,
            }
        )
    return rows


def bench_threads(
    n: int = 1024, n_rules: int = 128, workers: int = 8
) -> Dict[str, Any]:
    import gauss_jacobi_quad as gjq
    from scipy.special import roots_jacobi

    params = [(n, 0.5 + 0.1 * (i % 16), 1.0 + 0.15 * (i % 11)) for i in range(n_rules)]

    def run_seq(fn):
        for ni, a, b in params:
            fn(ni, a, b)

    def run_mt(fn):
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            list(ex.map(lambda p: fn(p[0], p[1], p[2]), params))

    t_gjq_1 = time_median_us(
        lambda: run_seq(gjq.gauss_jacobi),
        min_repeats=3,
        max_repeats=7,
        min_total_s=0.05,
    )
    t_gjq_mt = time_median_us(
        lambda: run_mt(gjq.gauss_jacobi), min_repeats=3, max_repeats=7, min_total_s=0.05
    )
    t_sp_1 = time_median_us(
        lambda: run_seq(roots_jacobi), min_repeats=3, max_repeats=5, min_total_s=0.05
    )
    t_sp_mt = time_median_us(
        lambda: run_mt(roots_jacobi), min_repeats=3, max_repeats=5, min_total_s=0.05
    )
    return {
        "n": n,
        "n_rules": n_rules,
        "workers": workers,
        "gjq_1t_ms": t_gjq_1 / 1e3,
        "gjq_mt_ms": t_gjq_mt / 1e3,
        "gjq_mt_scaling": t_gjq_1 / t_gjq_mt,
        "scipy_1t_ms": t_sp_1 / 1e3,
        "scipy_mt_ms": t_sp_mt / 1e3,
        "scipy_mt_scaling": t_sp_1 / t_sp_mt,
        "mt_speedup_vs_scipy": t_sp_mt / t_gjq_mt,
    }


def bench_py_boxing(
    ns: Sequence[int] = (64, 1024, 16384, 65536)
) -> List[Dict[str, Any]]:
    """Time Python transfer paths. This pass is separate from the Legendre table.

    ``dlpack_np`` is ``gjq.gauss_jacobi`` (DLPack v1.0 into NumPy).
    ``dlpack`` is ``gjq.gauss_jacobi_dlpack`` (raw DLPackBuffer pair).
    ``into`` is ``gjq.gauss_jacobi_into`` (zero-alloc write into preallocated arrays).
    """
    import gauss_jacobi_quad as gjq
    from gauss_jacobi_quad import _core

    rows: List[Dict[str, Any]] = []
    for n in ns:
        x_pre = np.empty(n, dtype=np.float64)
        w_pre = np.empty(n, dtype=np.float64)
        # into = gjq.gauss_jacobi_into
        t_dlpack_into = time_median_us(
            lambda n=n, xp=x_pre, wp=w_pre: gjq.gauss_jacobi_into(n, 0.0, 0.0, xp, wp)
        )
        # dlpack = gjq.gauss_jacobi_dlpack
        t_dlpack = time_median_us(lambda n=n: gjq.gauss_jacobi_dlpack(n, 0.0, 0.0))
        # dlpack_np = gjq.gauss_jacobi
        t_dlpack_np = time_median_us(lambda n=n: gjq.gauss_jacobi(n, 0.0, 0.0))
        t_buf = time_median_us(
            lambda n=n: tuple(
                np.frombuffer(v, dtype=np.float64)
                for v in _core.rule_buf(n, 0.0, 0.0, None)
            )
        )
        t_list = time_median_us(
            lambda n=n: tuple(
                np.asarray(v, dtype=np.float64) for v in _core.rule(n, 0.0, 0.0, "auto")
            )
        )
        rows.append(
            {
                "n": n,
                "dlpack_into_us": t_dlpack_into,
                "dlpack_us": t_dlpack,
                "dlpack_np_us": t_dlpack_np,
                "buf_us": t_buf,
                "list_us": t_list,
                "speedup": t_list / t_dlpack_np,
                "speedup_into": t_list / t_dlpack_into,
            }
        )
    return rows


def bench_scaling_accuracy() -> List[Dict[str, Any]]:
    import gauss_jacobi_quad as gjq
    import mpmath as mp

    mp.mp.dps = 50
    rows: List[Dict[str, Any]] = []
    # Case 1: tiny interval at large offset where naive scaling loses precision
    x0, w0 = gjq.gauss_jacobi(32, 0.0, 0.0)
    a1, b1 = 1e12, 1e12 + 1.0
    xs1, ws1 = gjq.gauss_jacobi_scale(x0, w0, 0.0, 0.0, a1, b1)
    naive_x1 = 0.5 * (b1 - a1) * x0 + 0.5 * (a1 + b1)
    exact_x1 = np.array(
        [
            float(
                (
                    mp.mpf(a1) * (1 - mp.mpf(float(xi)))
                    + mp.mpf(b1) * (1 + mp.mpf(float(xi)))
                )
                / 2
            )
            for xi in x0
        ]
    )
    rows.append(
        {
            "case": "offset [1e12, 1e12+1]",
            "gjq_max_ulp_err": float(
                np.max(np.abs(xs1 - exact_x1) / np.spacing(exact_x1))
            ),
            "naive_max_ulp_err": float(
                np.max(np.abs(naive_x1 - exact_x1) / np.spacing(exact_x1))
            ),
        }
    )
    # Case 2: weight factor ((b-a)/2)^(a+b+1) underflows to 0.0 while weights stay ok
    x2, w2 = gjq.gauss_jacobi(8, 1022.0, 0.0)
    a2, b2 = 0.0, 0.8
    xs2, ws2 = gjq.gauss_jacobi_scale(x2, w2, 1022.0, 0.0, a2, b2)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        naive_w2 = w2 * ((0.5 * (b2 - a2)) ** (1022.0 + 0.0 + 1.0))
    rows.append(
        {
            "case": "weight underflow a=1022, [0,0.8]",
            "gjq_all_finite_pos": bool(np.all(np.isfinite(ws2)) and np.all(ws2 > 0.0)),
            "gjq_min_w": float(np.min(ws2)),
            "naive_all_zero": bool(np.all(naive_w2 == 0.0)),
        }
    )
    # Case 3: wide interval [-1e308, 1e308] where naive (b-a) overflows to inf
    x3, w3 = gjq.gauss_jacobi(8, 0.0, 0.0)
    a3, b3 = -1.0e308, 1.0e308
    xs3, ws3 = gjq.gauss_jacobi_scale(x3, w3, 0.0, 0.0, a3, b3)
    with np.errstate(over="ignore", invalid="ignore"):
        naive_x3 = 0.5 * (b3 - a3) * x3 + 0.5 * (a3 + b3)
    rows.append(
        {
            "case": "wide interval [-1e308, 1e308]",
            "gjq_all_finite": bool(
                np.all(np.isfinite(xs3)) and np.all(np.isfinite(ws3))
            ),
            "naive_all_finite": bool(np.all(np.isfinite(naive_x3))),
        }
    )
    return rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=None, help="Write JSON results")
    args = parser.parse_args(argv)

    import gauss_jacobi_quad as gjq
    import scipy

    meta = {
        "machine": platform.machine(),
        "python": platform.python_version(),
        "gauss_jacobi_quad": getattr(gjq, "__version__", "unknown"),
        "gauss_jacobi_quad_file": getattr(gjq, "__file__", ""),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    print("META:", json.dumps(meta), flush=True)

    leg_ns = (16, 32, 64, 128, 256, 512, 1024, 4096, 16384, 65536)
    leg_rows = bench_legendre(leg_ns)
    loaded = load_libgjp_cinterp()
    c_abi: Dict[str, Any] | None = None
    if loaded is None:
        print(
            "C ABI: libgjp_cinterp not found; column is -- "
            "(set GJP_CINTERP or build bbdir/libgjp_cinterp.so)",
            flush=True,
        )
    else:
        lib, lib_path = loaded
        print(f"C ABI: {lib_path}", flush=True)
        c_abi = bench_c_abi(lib, leg_ns)
        c_abi["lib"] = lib_path
    c_leg: Dict[int, float] = {}
    c_jac: Dict[Tuple[int, float, float], float] = {}
    if c_abi is not None:
        c_leg = {int(row["n"]): float(row["c_abi_us"]) for row in c_abi["legendre"]}
        jac = c_abi["jacobi"]
        c_jac[(int(jac["n"]), float(jac["alpha"]), float(jac["beta"]))] = float(
            jac["c_abi_us"]
        )
    print("\n=== Gauss-Legendre (alpha=0, beta=0) [median us] ===", flush=True)
    print(
        f"{'n':>7} {'C_ABI':>11} {'GJQ(auto)':>11} {'SciPy(leg)':>11} {'vs_SP_leg':>10} "
        f"{'NumPy(leg)':>11} {'vs_NP':>10} {'SciPy(jac)':>11} "
        f"{'vs_SP_jac':>10} {'GW(dsteqr)':>11} {'vs_GW':>10}"
    )
    for r in leg_rows:
        g = r["gjq_auto_us"]
        sl = r["scipy_leg_us"]
        np_t = r.get("numpy_leg_us")
        sj = r.get("scipy_jac_us")
        gw = r.get("gjq_gw_us")
        c_us = c_leg.get(int(r["n"]))
        c_txt = f"{c_us:11.2f} " if c_us is not None else f"{'--':>11} "
        print(
            f"{r['n']:7d} {c_txt}{g:11.2f} {sl:11.2f} {sl / g:9.2f}x "
            + (f"{np_t:11.2f} {np_t / g:9.2f}x " if np_t else f"{'--':>11} {'--':>10} ")
            + (f"{sj:11.2f} {sj / g:9.2f}x " if sj else f"{'--':>11} {'--':>10} ")
            + (f"{gw:11.2f} {gw / g:9.2f}x" if gw else f"{'--':>11} {'--':>10}")
        )

    jac_cases = (
        (32, 0.5, 0.5),
        (128, 0.5, 0.5),
        (512, 0.5, 0.5),
        (1024, 0.5, 0.5),
        (2048, 0.5, 0.5),
        (4096, 0.5, 0.5),
        (16384, 0.5, 0.5),
        (65536, 0.5, 0.5),
        (128, 2.0, 5.0),
        (1024, 2.0, 5.0),
        (64, 20.0, 1.0),
        (256, 20.0, 1.0),
        (1024, 20.0, 1.0),
        (64, 50.0, 50.0),
        (256, 50.0, 50.0),
        (1024, 50.0, 50.0),
    )
    jac_rows = bench_jacobi(jac_cases)
    print("\n=== General Gauss-Jacobi [median us] ===", flush=True)
    print(
        f"{'n':>6} {'alpha':>6} {'beta':>6} {'C_ABI':>11} {'GJQ(auto)':>11} "
        f"{'SciPy(jac)':>11} {'vs_SciPy':>10} {'GW(dsteqr)':>11} {'vs_GW':>10}"
    )
    for r in jac_rows:
        g = r["gjq_auto_us"]
        sj = r.get("scipy_jac_us")
        gw = r.get("gjq_gw_us")
        c_us = c_jac.get((int(r["n"]), float(r["alpha"]), float(r["beta"])))
        c_txt = f"{c_us:11.2f} " if c_us is not None else f"{'--':>11} "
        print(
            f"{r['n']:6d} {r['alpha']:6.1f} {r['beta']:6.1f} {c_txt}{g:11.2f} "
            + (f"{sj:11.2f} {sj / g:9.2f}x " if sj else f"{'--':>11} {'--':>10} ")
            + (f"{gw:11.2f} {gw / g:9.2f}x" if gw else f"{'--':>11} {'--':>10}"),
            flush=True,
        )

    sym_rows = bench_sympy_small()
    print("\n=== Small-n vs SymPy [median us] ===", flush=True)
    for r in sym_rows:
        print(
            f"n={r['n']:2d} a={r['alpha']:g} b={r['beta']:g}: "
            f"GJQ={r['gjq_auto_us']:.2f}us  SymPy={r['sympy_us']:.1f}us  "
            f"speedup={r['speedup']:.0f}x",
            flush=True,
        )

    acc_cases = (
        (64, 0.0, 0.0),
        (64, -0.9, 20.0),
        (64, 20.0, 20.0),
        (64, 50.0, 50.0),
        (32, 150.0, 150.0),
        (32, 0.0, 200.0),
        (256, 30.0, 1.0),
        (256, 50.0, 50.0),
        (256, 80.0, 1.0),
        (512, 20.0, 20.0),
        (1024, 0.5, 0.5),
    )
    acc_rows = bench_accuracy_stress(acc_cases)
    print("\n=== Accuracy vs 40-digit mpmath ===", flush=True)
    print(
        f"{'n':>5} {'a':>5} {'b':>5} | {'GJQ node':>10} {'GJQ wt':>10} | "
        f"{'SciPy node':>10} {'SciPy wt':>10} {'SP status':>12}"
    )
    for r in acc_rows:
        rg = r["gjq"]
        rs = r["scipy"]
        print(
            f"{r['n']:5d} {r['alpha']:5.1f} {r['beta']:5.1f} | "
            f"{rg['node_err']:10.2e} {rg['wt_err']:10.2e} | "
            f"{rs['node_err']:10.2e} {rs['wt_err']:10.2e} {rs['reason']:>12}",
            flush=True,
        )

    mt = bench_threads(n=1024, n_rules=64, workers=8)
    print(
        f"\n=== Multi-threaded batch ({mt['n_rules']} rules, n={mt['n']}, "
        f"{mt['workers']} threads) ===\n"
        f"GJQ:   1T={mt['gjq_1t_ms']:.2f}ms  "
        f"{mt['workers']}T={mt['gjq_mt_ms']:.2f}ms  "
        f"scaling={mt['gjq_mt_scaling']:.2f}x\n"
        f"SciPy: 1T={mt['scipy_1t_ms']:.2f}ms  "
        f"{mt['workers']}T={mt['scipy_mt_ms']:.2f}ms  "
        f"scaling={mt['scipy_mt_scaling']:.2f}x\n"
        f"GJQ {mt['workers']}T vs SciPy {mt['workers']}T: "
        f"{mt['mt_speedup_vs_scipy']:.1f}x faster",
        flush=True,
    )

    boxing_rows = bench_py_boxing()
    print(
        "\n=== Python transfer paths [median us] ===\n"
        "into = gjq.gauss_jacobi_into; "
        "dlpack = gjq.gauss_jacobi_dlpack; "
        "dlpack_np = gjq.gauss_jacobi",
        flush=True,
    )
    for r in boxing_rows:
        print(
            f"n={r['n']:6d}: into={r['dlpack_into_us']:8.2f}us  "
            f"dlpack={r['dlpack_us']:8.2f}us  "
            f"dlpack_np={r['dlpack_np_us']:8.2f}us  "
            f"bytearray={r['buf_us']:8.2f}us  "
            f"list_box={r['list_us']:9.2f}us  "
            f"speedup_np={r['speedup']:.2f}x  "
            f"speedup_into={r['speedup_into']:.2f}x",
            flush=True,
        )

    scaling_rows = bench_scaling_accuracy()
    print("\n=== Interval scaling accuracy ===", flush=True)
    for r in scaling_rows:
        print(" ", r, flush=True)

    if args.json is not None:
        payload = {
            "meta": meta,
            "legendre": leg_rows,
            "jacobi": jac_rows,
            "sympy": sym_rows,
            "accuracy": acc_rows,
            "threads": mt,
            "c_abi": c_abi,
            "boxing": boxing_rows,
            "scaling": scaling_rows,
        }
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"\nWrote JSON results to {args.json}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
