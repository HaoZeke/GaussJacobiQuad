# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""ASV benchmarks: GaussJacobiQuad kernels, O(n) scaling, DLPack transfer, and threads.

Runs against the installed CPython extension (ISO_C_BINDING + DLPack v1.0).
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

try:
    import gauss_jacobi_quad as _gjq
    from gauss_jacobi_quad import _core, gauss_jacobi, gauss_jacobi_scale

    gauss_jacobi_dlpack = getattr(_gjq, "gauss_jacobi_dlpack", None)
    gauss_jacobi_into = getattr(_gjq, "gauss_jacobi_into", None)
    gauss_jacobi_scale_dlpack = getattr(_gjq, "gauss_jacobi_scale_dlpack", None)
except ImportError:  # pragma: no cover
    _core = None
    gauss_jacobi = None
    gauss_jacobi_dlpack = None
    gauss_jacobi_into = None
    gauss_jacobi_scale = None
    gauss_jacobi_scale_dlpack = None


def _skip_if_missing():
    if gauss_jacobi is None:
        raise NotImplementedError("gauss_jacobi_quad not installed")


class TimeMethods:
    """Wall-clock across methods and Jacobi (alpha, beta) regimes."""

    timeout = 60
    repeat = (3, 10, 10.0)
    warmup_time = 0.2
    params = [
        [16, 64, 256],
        ["auto", "algo665", "glr", "sturm", "rec"],
        [(0.0, 0.0), (0.5, 0.5), (5.0, 5.0)],
    ]
    param_names = ["n", "method", "ab"]

    def setup(self, n, method, ab):
        _skip_if_missing()
        self.n = n
        self.method = None if method == "auto" else method
        self.alpha, self.beta = ab
        gauss_jacobi(self.n, self.alpha, self.beta, method=self.method)

    def time_rule(self, n, method, ab):
        gauss_jacobi(self.n, self.alpha, self.beta, method=self.method)


class TimeLargeNLegendre:
    """True O(n) iteration-free Legendre scaling (bogaert/glr/auto) up to n=16384."""

    timeout = 60
    repeat = (3, 10, 10.0)
    warmup_time = 0.2
    params = [
        [64, 256, 1024, 4096, 16384],
        ["auto", "bogaert", "glr"],
    ]
    param_names = ["n", "method"]

    def setup(self, n, method):
        _skip_if_missing()
        self.n = n
        self.method = None if method == "auto" else method
        gauss_jacobi(self.n, 0.0, 0.0, method=self.method)

    def time_legendre(self, n, method):
        gauss_jacobi(self.n, 0.0, 0.0, method=self.method)


class TimeEnds:
    """Gauss, Radau and Lobatto rules with logarithms and barycentric weights."""

    timeout = 60
    repeat = (3, 10, 10.0)
    warmup_time = 0.2
    params = [
        [16, 256, 4096],
        ["none", "left", "right", "both"],
        [(0.0, 0.0), (-0.5, 5.0)],
    ]
    param_names = ["n", "ends", "ab"]

    def setup(self, n, ends, ab):
        _skip_if_missing()
        if not hasattr(_gjq, "gauss_jacobi_ends"):
            raise NotImplementedError("gauss_jacobi_ends unavailable on this commit")
        self.alpha, self.beta = ab

    def time_ends(self, n, ends, ab):
        _gjq.gauss_jacobi_ends(n, self.alpha, self.beta, ends)


class TimeTransferPath:
    """Compare CPython return paths: DLPack into/v1.0, NumPy, bytearray, list."""

    timeout = 60
    repeat = (3, 10, 10.0)
    warmup_time = 0.2
    params = [
        [64, 1024, 16384],
        ["dlpack_into", "dlpack", "dlpack_numpy", "bytearray", "list_box"],
    ]
    param_names = ["n", "path"]

    def setup(self, n, path):
        _skip_if_missing()
        self.n = n
        if path == "dlpack_into" and not hasattr(_core, "rule_into_dlpack"):
            raise NotImplementedError("rule_into_dlpack unavailable on this commit")
        if path in ("dlpack", "dlpack_numpy") and not hasattr(_core, "rule_dlpack"):
            raise NotImplementedError("rule_dlpack unavailable on this commit")
        if path == "bytearray" and not hasattr(_core, "rule_buf"):
            raise NotImplementedError("rule_buf unavailable on this commit")
        if path == "dlpack_into":
            self.x_out = np.empty(n, dtype=np.float64)
            self.w_out = np.empty(n, dtype=np.float64)
        self.path = path

    def time_transfer(self, n, path):
        if path == "dlpack_into":
            gauss_jacobi_into(n, 0.0, 0.0, self.x_out, self.w_out)
            return self.x_out, self.w_out
        if path == "dlpack":
            return gauss_jacobi_dlpack(n, 0.0, 0.0)
        if path == "dlpack_numpy":
            xb, wb = _core.rule_dlpack(n, 0.0, 0.0, None)
            return np.from_dlpack(xb), np.from_dlpack(wb)
        if path == "bytearray":
            x_ba, w_ba = _core.rule_buf(n, 0.0, 0.0, None)
            return np.frombuffer(x_ba, dtype=np.float64), np.frombuffer(
                w_ba, dtype=np.float64
            )
        x_l, w_l = _core.rule(n, 0.0, 0.0, None)
        return np.asarray(x_l, dtype=np.float64), np.asarray(w_l, dtype=np.float64)


class TimeScaleInterval:
    """Exact EFT interval scaling [-1, 1] -> [a, b] via DLPack vs legacy bytearray."""

    timeout = 60
    repeat = (3, 10, 10.0)
    warmup_time = 0.2
    params = [
        [64, 1024, 16384],
        ["dlpack_numpy", "dlpack_raw", "bytearray"],
    ]
    param_names = ["n", "path"]

    def setup(self, n, path):
        _skip_if_missing()
        self.n = n
        self.path = path
        self.x_np, self.w_np = gauss_jacobi(n, 0.5, 1.5)
        if path == "dlpack_raw":
            if gauss_jacobi_dlpack is None or gauss_jacobi_scale_dlpack is None:
                raise NotImplementedError("rule_dlpack unavailable on this commit")
            self.x_buf, self.w_buf = gauss_jacobi_dlpack(n, 0.5, 1.5)
        elif path == "bytearray":
            if not hasattr(_core, "scale_buf"):
                raise NotImplementedError("scale_buf unavailable on this commit")

    def time_scale(self, n, path):
        if path == "dlpack_raw":
            return gauss_jacobi_scale_dlpack(
                self.x_buf, self.w_buf, 0.5, 1.5, -2.0, 5.0
            )
        if path == "bytearray":
            x_ba, w_ba = _core.scale_buf(
                self.x_np.tobytes(), self.w_np.tobytes(), 0.5, 1.5, -2.0, 5.0
            )
            return np.frombuffer(x_ba, dtype=np.float64), np.frombuffer(
                w_ba, dtype=np.float64
            )
        return gauss_jacobi_scale(self.x_np, self.w_np, 0.5, 1.5, -2.0, 5.0)


class TimeThreadScaling:
    """GIL-released batched rule evaluation across Python threads (32 rules, n=1024)."""

    timeout = 60
    repeat = (3, 7, 10.0)
    warmup_time = 0.2
    params = [1, 4]
    param_names = ["threads"]

    def setup(self, threads):
        _skip_if_missing()
        self.tasks = [(1024, 0.25 * (i % 5), 0.5 * (i % 3)) for i in range(32)]
        self.threads = threads

    def time_batch(self, threads):
        if threads == 1:
            for n, a, b in self.tasks:
                gauss_jacobi(n, a, b)
            return
        with ThreadPoolExecutor(max_workers=threads) as ex:
            list(ex.map(lambda t: gauss_jacobi(t[0], t[1], t[2]), self.tasks))
