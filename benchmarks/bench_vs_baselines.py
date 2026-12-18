# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""ASV shootout: GaussJacobiQuad vs SciPy, NumPy, LAPACK GW, and 40-digit mpmath."""

from __future__ import annotations

import numpy as np

try:
    from gauss_jacobi_quad import gauss_jacobi
except ImportError:  # pragma: no cover
    gauss_jacobi = None

try:
    from scipy.special import roots_jacobi, roots_legendre
except ImportError:  # pragma: no cover
    roots_jacobi = None
    roots_legendre = None

try:
    import mpmath as mp
except ImportError:  # pragma: no cover
    mp = None


_MPMATH_CACHE: dict[tuple[int, float, float], tuple[np.ndarray, np.ndarray]] = {}


def _skip_if_missing():
    if gauss_jacobi is None:
        raise NotImplementedError("gauss_jacobi_quad not installed")


def _mpmath_jacobi_ref(
    n: int, alpha: float, beta: float
) -> tuple[np.ndarray, np.ndarray]:
    """40-digit mpmath Golub-Welsch oracle cached per (n, alpha, beta)."""
    key = (n, float(alpha), float(beta))
    if key in _MPMATH_CACHE:
        return _MPMATH_CACHE[key]
    if mp is None:
        raise NotImplementedError("mpmath not installed")
    with mp.workdps(40):
        a = mp.mpf(str(alpha))
        b = mp.mpf(str(beta))
        ab = a + b
        j_mat = mp.zeros(n, n)
        for k in range(n):
            kf = mp.mpf(k)
            if k == 0:
                j_mat[0, 0] = (b - a) / (ab + 2)
            else:
                num = b * b - a * a
                den = (2 * kf + ab) * (2 * kf + ab + 2)
                j_mat[k, k] = num / den
            if k < n - 1:
                kp1 = kf + 1
                num = 4 * kp1 * (kp1 + a) * (kp1 + b) * (kp1 + ab)
                den = (2 * kp1 + ab - 1) * (2 * kp1 + ab) ** 2 * (2 * kp1 + ab + 1)
                off = mp.sqrt(num / den)
                j_mat[k, k + 1] = off
                j_mat[k + 1, k] = off
        evals, evecs = mp.eigh(j_mat)
        mu0 = mp.power(2, ab + 1) * mp.gamma(a + 1) * mp.gamma(b + 1) / mp.gamma(ab + 2)
        xs = np.array([float(evals[i]) for i in range(n)], dtype=np.float64)
        ws = np.array(
            [float(mu0 * (evecs[0, i] ** 2)) for i in range(n)], dtype=np.float64
        )
        order = np.argsort(xs)
        res = (xs[order], ws[order])
    _MPMATH_CACHE[key] = res
    return res


class TimeLegendreVsBaselines:
    """Head-to-head Gauss-Legendre: GaussJacobiQuad vs SciPy, NumPy, and GW."""

    timeout = 60
    repeat = (3, 7, 10.0)
    warmup_time = 0.2
    params = [
        [16, 64, 256, 1024, 4096],
        [
            "gjq_auto",
            "gjq_bogaert",
            "scipy_legendre",
            "numpy_leggauss",
            "gjq_gw_lapack",
        ],
    ]
    param_names = ["n", "impl"]

    def setup(self, n, impl):
        _skip_if_missing()
        if impl == "gjq_bogaert" and n < 21:
            raise NotImplementedError("bogaert requires n >= 21")
        if impl == "scipy_legendre" and roots_legendre is None:
            raise NotImplementedError("scipy not installed")
        if impl in ("numpy_leggauss", "gjq_gw_lapack") and n > 1024:
            raise NotImplementedError("O(n^3) dense eigensolver skipped for n > 1024")
        self.n = n
        self.impl = impl

    def time_legendre(self, n, impl):
        if impl == "gjq_auto":
            return gauss_jacobi(n, 0.0, 0.0)
        if impl == "gjq_bogaert":
            return gauss_jacobi(n, 0.0, 0.0, method="bogaert")
        if impl == "scipy_legendre":
            return roots_legendre(n)
        if impl == "numpy_leggauss":
            return np.polynomial.legendre.leggauss(n)
        return gauss_jacobi(n, 0.0, 0.0, method="gw")


class TimeJacobiVsSciPy:
    """Head-to-head general Gauss-Jacobi wall time: GaussJacobiQuad auto vs SciPy."""

    timeout = 60
    repeat = (3, 7, 10.0)
    warmup_time = 0.2
    params = [
        [32, 256, 1024],
        [(0.5, 0.5), (5.0, 5.0), (50.0, 50.0)],
        ["gjq_auto", "scipy_jacobi"],
    ]
    param_names = ["n", "ab", "impl"]

    def setup(self, n, ab, impl):
        _skip_if_missing()
        if impl == "scipy_jacobi" and roots_jacobi is None:
            raise NotImplementedError("scipy not installed")
        self.n = n
        self.alpha, self.beta = ab
        self.impl = impl

    def time_jacobi(self, n, ab, impl):
        if impl == "gjq_auto":
            return gauss_jacobi(self.n, self.alpha, self.beta)
        return roots_jacobi(self.n, self.alpha, self.beta)


class TrackAccuracyVsMpmath:
    """Max node & relative weight error vs 40-digit mpmath oracle (lower is better)."""

    timeout = 120
    repeat = 1
    number = 1
    params = [
        [32, 64, 128],
        [(0.0, 0.0), (5.0, 5.0), (20.0, 20.0)],
        ["gjq_auto", "scipy_jacobi"],
    ]
    param_names = ["n", "ab", "impl"]
    unit = "err"
    less_is_better = True

    def setup(self, n, ab, impl):
        _skip_if_missing()
        if impl == "scipy_jacobi" and roots_jacobi is None:
            raise NotImplementedError("scipy not installed")
        self.n = n
        self.alpha, self.beta = ab
        self.impl = impl
        self.ref_x, self.ref_w = _mpmath_jacobi_ref(n, ab[0], ab[1])

    def _compute(self):
        if self.impl == "gjq_auto":
            x, w = gauss_jacobi(self.n, self.alpha, self.beta)
        else:
            x, w = roots_jacobi(self.n, self.alpha, self.beta)
        order = np.argsort(x)
        return x[order], w[order]

    def track_max_node_err(self, n, ab, impl):
        x, _ = self._compute()
        return float(np.max(np.abs(x - self.ref_x)))

    def track_max_rel_weight_err(self, n, ab, impl):
        _, w = self._compute()
        denom = np.maximum(np.abs(self.ref_w), 1e-300)
        return float(np.max(np.abs(w - self.ref_w) / denom))
