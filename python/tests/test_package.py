# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Tests against the CPython extension (not ctypes)."""

from __future__ import annotations

import csv
import importlib.util
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from gauss_jacobi_quad import (
    GJP_ERR_ALPHA,
    GJP_ERR_BETA,
    GJP_ERR_BOGAERT_AB,
    GJP_ERR_BOUNDS,
    GJP_ERR_ENDS,
    GJP_ERR_NPTS,
    GJP_OK,
    DLPackBuffer,
    GaussJacobiError,
    JacobiRule,
    __version__,
    gauss_jacobi,
    gauss_jacobi_dlpack,
    gauss_jacobi_ends,
    gauss_jacobi_into,
    gauss_jacobi_scale,
    gauss_jacobi_scale_dlpack,
    gauss_lobatto,
    gauss_radau,
    status_string,
)


def test_is_compiled_extension():
    import gauss_jacobi_quad._core as core

    assert hasattr(core, "rule")
    assert hasattr(core, "GaussJacobiError")
    assert core.__name__ == "gauss_jacobi_quad._core"
    # Must be a real extension module, not a pure-Python / ctypes loader
    spec = importlib.util.find_spec("gauss_jacobi_quad._core")
    assert spec is not None
    assert spec.origin is not None
    assert not spec.origin.endswith(".py")
    assert "ctypes" not in (spec.origin or "").lower()


def test_version():
    assert __version__ == "0.6.1"


def test_extension_so_naming():
    """Wheel path is either Stable ABI (abi3) or free-threaded (cpXXXt)."""
    import importlib.metadata as md
    import sysconfig

    try:
        dist = md.distribution("gauss-jacobi-quad")
    except md.PackageNotFoundError:
        pytest.skip("not installed as a distribution")
    files = [str(f) for f in (dist.files or [])]
    so = [
        f for f in files if "_core" in f and (f.endswith(".so") or f.endswith(".pyd"))
    ]
    if not so:
        pytest.skip("no extension file recorded")
    path = so[0]
    ft = bool(sysconfig.get_config_var("Py_GIL_DISABLED"))
    if ft:
        # Free-threaded wheels use the full ABI tag, not abi3
        assert "abi3" not in path or "t" in path, path
    else:
        if "abi3" not in path and "cpython" in path:
            pytest.skip(f"source/local GIL build: {path}")
        assert "abi3" in path, path


def test_status_string_and_constants():
    assert GJP_OK == 0
    assert GJP_ERR_BOGAERT_AB == 5
    assert "ok" in status_string(0).lower()
    assert "bogaert" in status_string(5).lower()


def test_auto_and_glr():
    x, w = gauss_jacobi(32, 0.0, 0.0)
    assert x.shape == (32,) and w.shape == (32,)
    assert np.all(w > 0) and np.all(np.isfinite(x))
    assert np.all((x > -1.0) & (x < 1.0))
    xg, wg = gauss_jacobi(40, 0.5, 0.5, method="glr")
    xa, wa = gauss_jacobi(40, 0.5, 0.5, method="algo665")
    assert np.allclose(np.sort(xg), np.sort(xa), atol=1e-12)
    assert np.allclose(wg[np.argsort(xg)], wa[np.argsort(xa)], atol=1e-11)


def test_glr_high_ab_matches_algo665():
    """Regression: large α,β used to skip the leftmost root in GLR."""
    n, a, b = 50, 5.0, 5.0
    xg, wg = gauss_jacobi(n, a, b, method="glr")
    xa, wa = gauss_jacobi(n, a, b, method="algo665")
    assert xg.shape == (n,)
    assert np.all(np.diff(np.sort(xg)) > 0)
    assert np.allclose(np.sort(xg), np.sort(xa), atol=1e-12)
    assert np.allclose(wg[np.argsort(xg)], wa[np.argsort(xa)], atol=1e-11)


def test_methods_rec_gw_sturm():
    for meth in ("rec", "gw", "algo665", "sturm"):
        x, w = gauss_jacobi(8, 0.0, 0.0, method=meth)
        assert x.shape == (8,) and np.all(w > 0)


def test_bogaert_ok_and_policy():
    for n in (1, 4, 32, 64):
        x, w = gauss_jacobi(n, 0.0, 0.0, method="bogaert")
        x_auto, w_auto = gauss_jacobi(n, 0.0, 0.0)
        assert np.array_equal(x, x_auto) and np.array_equal(w, w_auto)
        assert np.all(np.diff(x) > 0) and np.all(w > 0)
        assert abs(float(np.sum(w)) - 2.0) < 1e-14
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi(32, 0.5, 0.0, method="bogaert")
    assert "bogaert" in str(ei.value).lower() or "status=5" in str(ei.value)


def test_bad_npts():
    with pytest.raises(GaussJacobiError):
        gauss_jacobi(0, 0.0, 0.0)


def test_rule_rejects_nonfinite_parameters():
    """NaN and +/-inf alpha/beta must return GJP_ERR_ALPHA / GJP_ERR_BETA."""
    for bad in (math.nan, math.inf, -math.inf):
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi(8, bad, 0.0, method="auto")
        assert _status_code(ei.value) == GJP_ERR_ALPHA
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi(8, 0.0, bad, method="rec")
        assert _status_code(ei.value) == GJP_ERR_BETA


def test_scale_polynomial_on_interval():
    """∫_0^3 (3-t) t^2 t^3 dt = 729/14, alpha=1, beta=2."""
    alpha, beta, a, b = 1.0, 2.0, 0.0, 3.0
    x, w = gauss_jacobi(8, alpha, beta, method="rec")
    xs, ws = gauss_jacobi_scale(x, w, alpha, beta, a, b)
    quad = float(np.dot(ws, xs**3))
    assert abs(quad - 729.0 / 14.0) < 1e-12
    assert abs(float(np.sum(ws)) - 27.0 / 4.0) < 1e-12
    assert np.all((xs > a) & (xs < b))
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, alpha, beta, b, a)
    assert "status=7" in str(ei.value)
    assert GJP_ERR_BOUNDS == 7


def _status_code(exc):
    text = str(exc)
    marker = "status="
    start = text.rfind(marker)
    assert start >= 0, text
    return int(text[start + len(marker) :].split(")", 1)[0].split(",", 1)[0])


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
    assert _status_code(ei.value) == GJP_ERR_BOUNDS
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, np.nan, 0.0, 0.0, 1.0)
    assert _status_code(ei.value) == GJP_ERR_ALPHA
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, 0.0, np.nan, 0.0, 1.0)
    assert _status_code(ei.value) == GJP_ERR_BETA


def test_scale_endpoints_and_weight_overflow():
    """Endpoints stay inside [a, b]. An overflowing weight product is status 7."""
    xs, _ws = gauss_jacobi_scale([-1.0], [1.0], 0.0, 0.0, 1.0, 1.0e16)
    assert xs[0] == 1.0
    xn = math.nextafter(-1.0, 0.0)
    xs, _ws = gauss_jacobi_scale([xn], [1.0], 0.0, 0.0, 1.0, 1.0e16)
    assert math.isfinite(float(xs[0])) and 1.0 < float(xs[0]) < 1.0e16
    xs, _ws = gauss_jacobi_scale([-1.0], [1.0], 0.0, 0.0, 1.0e6, 1.0e20)
    assert xs[0] == 1.0e6
    hi = sys.float_info.max
    xs, _ws = gauss_jacobi_scale([1.0], [1.0], 0.0, 0.0, 1.0e308, hi)
    assert math.isfinite(float(xs[0])) and float(xs[0]) == hi
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale([0.0], [2.0], 0.0, 0.0, -1.0e308, 1.0e308)
    assert _status_code(ei.value) == GJP_ERR_BOUNDS
    assert "status=7" in str(ei.value)
    assert "non-finite scaled node or weight" in str(ei.value)
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale([np.nan], [1.0], 0.0, 0.0, 0.0, 1.0)
    assert _status_code(ei.value) == GJP_ERR_BOUNDS
    assert "status=7" in str(ei.value)
    assert "non-finite scaled node or weight" in str(ei.value)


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
    x, w = gauss_jacobi(4, 1022.0, 0.0, method="rec")
    _xs, ws = gauss_jacobi_scale(x, w, 1022.0, 0.0, 0.0, 0.8)
    assert np.all(np.isfinite(ws)) and np.all(ws > 1.0e-120) and np.all(ws < 1.0e-80)
    x, w = gauss_jacobi(8, 0.0, 0.0, method="rec")
    _xs, ws = gauss_jacobi_scale(x, w, 1023.0, 0.0, -2.0, 2.0)
    assert np.all(np.isfinite(ws)) and np.all(ws > 1.0e300)
    tiny = float(np.nextafter(0.0, 1.0))
    _xs, ws = gauss_jacobi_scale([0.0], [1.0], -0.25, -0.25, 0.0, tiny)
    assert math.isfinite(float(ws[0])) and 1.0e-170 < float(ws[0]) < 1.0e-150
    _xs, ws = gauss_jacobi_scale([0.0], [1.0], -0.9, -0.9, 0.0, tiny)
    assert math.isfinite(float(ws[0])) and float(ws[0]) > 1.0e250


def test_scale_alpha1023_unit_weight_overflows():
    """w=1 on [-2, 2] with alpha=1023 is 2**1024 and must be status 7."""
    x = np.array([0.25])
    w = np.array([1.0])
    with pytest.raises(GaussJacobiError) as ei:
        gauss_jacobi_scale(x, w, 1023.0, 0.0, -2.0, 2.0)
    assert _status_code(ei.value) == GJP_ERR_BOUNDS
    pred = math.nextafter(1.0, 0.0)
    _xs, ws = gauss_jacobi_scale([0.25], [pred], 1023.0, 0.0, -2.0, 2.0)
    assert float(ws[0]) == sys.float_info.max


def test_zero_boxing_buffer_writable_and_large_n():
    """Buffer fast path returns writable C-contiguous arrays and survives large n."""
    x, w = gauss_jacobi(10000, 0.0, 0.0)
    assert x.shape == (10000,) and w.shape == (10000,)
    assert x.dtype == np.float64 and w.dtype == np.float64
    assert x.flags.writeable and x.flags.c_contiguous
    assert w.flags.writeable and w.flags.c_contiguous
    assert abs(float(np.sum(w)) - 2.0) < 1e-13
    assert np.all(np.diff(x) > 0.0)
    x[0] = x[0]
    w[0] = w[0]
    xs, ws = gauss_jacobi_scale(x, w, 0.0, 0.0, -2.0, 4.0)
    assert xs.flags.writeable and ws.flags.writeable
    assert abs(float(np.sum(ws)) - 6.0) < 1e-12


def test_dlpack_v1_zero_copy_alignment_and_lifetime():
    """DLPackBuffer exports 64-byte aligned zero-copy DLPack v1.0 & v0.8 capsules."""
    import gc

    xb, wb = gauss_jacobi_dlpack(256, 0.5, 1.5, method="auto")
    assert isinstance(xb, DLPackBuffer) and isinstance(wb, DLPackBuffer)
    assert xb.shape == (256,) and xb.ndim == 1 and xb.size == 256
    assert xb.nbytes == 256 * 8 and xb.dtype == "float64"
    assert xb.__dlpack_device__() == (1, 0)
    assert (xb.data_ptr % 64) == 0 and (wb.data_ptr % 64) == 0
    assert "DLPackBuffer" in repr(xb)

    # Zero-copy import into NumPy via DLPack preserves pointer identity
    np_ver = tuple(int(p) for p in np.__version__.split(".")[:2])
    x_np = np.from_dlpack(xb)
    w_np = np.from_dlpack(wb)
    assert x_np.__array_interface__["data"][0] == xb.data_ptr
    assert w_np.__array_interface__["data"][0] == wb.data_ptr
    # NumPy >= 2.3 preserves DLPack v1.0 writability (flags == 0)
    if np_ver >= (2, 3):
        assert x_np.flags.writeable and w_np.flags.writeable

    # Explicit copy=True produces a distinct pointer with identical data
    if np_ver >= (2, 1):
        x_copy = np.from_dlpack(xb, copy=True)
        assert x_copy.__array_interface__["data"][0] != xb.data_ptr
        assert np.array_equal(x_copy, x_np)

    # Unconsumed v1.0 (zero-copy and copy=True) and v0.8 capsules clean up cleanly
    cap_v1 = xb.__dlpack__(max_version=(1, 0))
    cap_v1_copy = xb.__dlpack__(max_version=(1, 0), copy=True)
    cap_v0 = xb.__dlpack__()
    del cap_v1, cap_v1_copy, cap_v0

    # Direct Python instantiation must be disallowed
    with pytest.raises(TypeError):
        DLPackBuffer()

    # Unsupported dl_device raises BufferError per Array API / DLPack spec
    with pytest.raises(BufferError):
        xb.__dlpack__(max_version=(1, 0), dl_device=(2, 0))

    # Dropping DLPackBuffer handles while NumPy views remain alive must stay valid
    x_snap = x_np.copy()
    w_snap = w_np.copy()
    del xb, wb
    gc.collect()
    assert np.array_equal(x_np, x_snap)
    assert np.array_equal(w_np, w_snap)


def test_dlpack_scale_and_xp_device_contract():
    """Verify xp='dlpack'/Array API dispatch and GPU silent-copy rejection."""
    xb, wb = gauss_jacobi(64, 1.0, 2.0, xp="dlpack")
    assert isinstance(xb, DLPackBuffer) and isinstance(wb, DLPackBuffer)

    # Scaling DLPackBuffer directly keeps DLPackBuffer type and does not mutate inputs
    x_before = np.from_dlpack(xb).copy()
    xs_b, ws_b = gauss_jacobi_scale(xb, wb, 1.0, 2.0, 0.0, 3.0)
    assert isinstance(xs_b, DLPackBuffer) and isinstance(ws_b, DLPackBuffer)
    assert np.array_equal(np.from_dlpack(xb), x_before)

    xs_d, ws_d = gauss_jacobi_scale_dlpack(xb, wb, 1.0, 2.0, 0.0, 3.0)
    assert np.array_equal(np.from_dlpack(xs_d), np.from_dlpack(xs_b))
    assert np.array_equal(np.from_dlpack(ws_d), np.from_dlpack(ws_b))

    # Non-contiguous slice coerces cleanly via fallback without crashing
    x_full, w_full = gauss_jacobi(16, 0.0, 0.0)
    xs_sub, ws_sub = gauss_jacobi_scale(x_full[::2], w_full[::2], 0.0, 0.0, 0.0, 2.0)
    assert xs_sub.shape == (8,) and np.all((xs_sub > 0.0) & (xs_sub < 2.0))

    # Synthetic GPU tensor must be rejected explicitly (no silent GPU-to-CPU transfer)
    class _FakeCudaTensor:
        ndim = 1

        def __dlpack_device__(self):
            return (2, 0)  # kDLCUDA

        def __dlpack__(self, **kwargs):
            raise AssertionError("__dlpack__ must not be invoked on GPU tensor")

    with pytest.raises(ValueError, match="silent GPU-to-CPU"):
        gauss_jacobi_scale(_FakeCudaTensor(), _FakeCudaTensor(), 0.0, 0.0, 0.0, 1.0)

    # Synthetic Array API namespace with explicit device placement
    class _FakeArray:
        def __init__(self, arr, dev="cpu"):
            self.arr = arr
            self.device = dev

        def to(self, *, device):
            return _FakeArray(self.arr.copy(), dev=device)

    class _FakeXP:
        __name__ = "fake_gpu_xp"

        @staticmethod
        def from_dlpack(obj):
            return _FakeArray(np.from_dlpack(obj), dev="cpu")

    fx, fw = gauss_jacobi(32, 0.0, 0.0, xp=_FakeXP, device="cuda:0")
    assert isinstance(fx, _FakeArray) and fx.device == "cuda:0"
    assert isinstance(fw, _FakeArray) and fw.device == "cuda:0"
    assert fx.arr.shape == (32,) and abs(float(np.sum(fw.arr)) - 2.0) < 1e-13

    # Non-CPU device without xp is rejected rather than silently returning CPU NumPy
    with pytest.raises(ValueError, match="xp="):
        gauss_jacobi(8, 0.0, 0.0, device="cuda")

    # Explicit CPU placement on NumPy succeeds cleanly
    x_cpu, w_cpu = gauss_jacobi(16, 0.0, 0.0, xp=np, device="cpu")
    assert isinstance(x_cpu, np.ndarray) and x_cpu.shape == (16,)
    assert abs(float(np.sum(w_cpu)) - 2.0) < 1e-13

    # Negative max_version is rejected
    xb_neg, _ = gauss_jacobi_dlpack(8, 0.0, 0.0)
    with pytest.raises(ValueError, match="non-negative"):
        xb_neg.__dlpack__(max_version=(-1, 0))


def test_dlpack_into_zero_alloc_and_guards():
    """gauss_jacobi_into writes directly into preallocated DLPack buffers."""
    x_ref, w_ref = gauss_jacobi(64, 0.5, 1.5, method="auto")

    # Preallocated NumPy arrays (including sliced view with non-zero byte_offset)
    x_pad = np.full(66, -99.0, dtype=np.float64)
    w_pad = np.full(66, -99.0, dtype=np.float64)
    gauss_jacobi_into(64, 0.5, 1.5, x_pad[1:65], w_pad[1:65], method="auto")
    assert x_pad[0] == -99.0 and x_pad[-1] == -99.0
    assert w_pad[0] == -99.0 and w_pad[-1] == -99.0
    assert np.array_equal(x_pad[1:65], x_ref)
    assert np.array_equal(w_pad[1:65], w_ref)

    # Preallocated DLPackBuffer reuse
    xb, wb = gauss_jacobi_dlpack(64, 0.0, 0.0)
    gauss_jacobi_into(64, 0.5, 1.5, xb, wb, method="auto")
    assert np.array_equal(np.from_dlpack(xb), x_ref)
    assert np.array_equal(np.from_dlpack(wb), w_ref)

    # Reject read-only NumPy destination
    x_ro = np.zeros(64, dtype=np.float64)
    w_ok = np.zeros(64, dtype=np.float64)
    x_ro.flags.writeable = False
    with pytest.raises(ValueError, match="writable"):
        gauss_jacobi_into(64, 0.5, 1.5, x_ro, w_ok)

    # Reject overlapping buffers
    buf = np.zeros(96, dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        gauss_jacobi_into(64, 0.5, 1.5, buf[:64], buf[32:96])
    with pytest.raises(ValueError, match="overlap"):
        gauss_jacobi_into(64, 0.5, 1.5, buf[:64], buf[:64])

    # Reject length mismatch
    with pytest.raises(ValueError, match="match npts"):
        gauss_jacobi_into(64, 0.5, 1.5, np.zeros(32), np.zeros(64))

    # Reject GPU destination explicitly
    class _FakeCudaDst:
        def __dlpack_device__(self):
            return (2, 0)

        def __dlpack__(self, **kwargs):
            raise AssertionError("__dlpack__ must not be invoked on GPU tensor")

    with pytest.raises(ValueError, match="silent GPU-to-CPU"):
        gauss_jacobi_into(64, 0.5, 1.5, _FakeCudaDst(), w_ok)


def test_dlpack_torch_cpu_and_optional_cuda():
    """Verify live zero-copy DLPack interop with PyTorch CPU (and CUDA if present)."""
    torch = pytest.importorskip("torch")

    xt, wt = gauss_jacobi(128, 0.5, 0.5, xp=torch)
    assert isinstance(xt, torch.Tensor) and xt.device.type == "cpu"
    assert xt.dtype == torch.float64 and xt.shape == (128,)
    assert wt.dtype == torch.float64 and wt.shape == (128,)

    # Direct zero-copy pointer identity from DLPackBuffer -> torch.from_dlpack
    xb, wb = gauss_jacobi_dlpack(128, 0.5, 0.5)
    xt_direct = torch.from_dlpack(xb)
    assert xt_direct.data_ptr() == xb.data_ptr

    # Zero-allocation direct write into preallocated PyTorch CPU tensors
    x_pre = torch.empty(128, dtype=torch.float64)
    w_pre = torch.empty(128, dtype=torch.float64)
    gauss_jacobi_into(128, 0.5, 0.5, x_pre, w_pre)
    assert torch.equal(x_pre, xt) and torch.equal(w_pre, wt)

    # CPU PyTorch tensor round-trips through gauss_jacobi_scale preserving torch.Tensor
    xts, wts = gauss_jacobi_scale(xt, wt, 0.5, 0.5, -2.0, 5.0)
    assert isinstance(xts, torch.Tensor) and xts.device.type == "cpu"
    assert isinstance(wts, torch.Tensor) and wts.device.type == "cpu"

    if torch.cuda.is_available():
        xg, wg = gauss_jacobi(256, 0.0, 0.0, xp=torch, device="cuda")
        assert xg.is_cuda and wg.is_cuda and xg.dtype == torch.float64
        assert abs(float(wg.sum().item()) - 2.0) < 1e-13
        # Pinned CUDA host memory (kDLCUDAHost) direct write + async DMA upload
        x_pin = torch.empty(256, dtype=torch.float64, pin_memory=True)
        w_pin = torch.empty(256, dtype=torch.float64, pin_memory=True)
        gauss_jacobi_into(256, 0.0, 0.0, x_pin, w_pin)
        xg_dma = x_pin.to("cuda", non_blocking=True)
        wg_dma = w_pin.to("cuda", non_blocking=True)
        assert torch.equal(xg_dma, xg) and torch.equal(wg_dma, wg)
        # GPU tensors passed to scale / into must reject silent host transfers
        with pytest.raises(ValueError, match="silent GPU-to-CPU"):
            gauss_jacobi_scale(xg, wg, 0.0, 0.0, 0.0, 1.0)
        with pytest.raises(ValueError, match="silent GPU-to-CPU"):
            gauss_jacobi_into(256, 0.0, 0.0, xg, wg)


def _assert_writable_f64(x, w, n):
    assert isinstance(x, np.ndarray) and isinstance(w, np.ndarray)
    assert x.shape == (n,) and w.shape == (n,)
    assert x.dtype == np.float64 and w.dtype == np.float64
    assert bool(x.flags.writeable) and bool(w.flags.writeable)
    x[0] = x[0]
    w[0] = w[0]


def _dl_types():
    """ctypes mirrors of the DLPack 1.0 / 0.8 structs in GaussJacobiQuadDLPack.h."""
    import ctypes
    from ctypes import (
        POINTER,
        c_int32,
        c_int64,
        c_uint8,
        c_uint16,
        c_uint32,
        c_uint64,
        c_void_p,
    )

    class DLDevice(ctypes.Structure):
        _fields_ = [("device_type", c_int32), ("device_id", c_int32)]

    class DLDataType(ctypes.Structure):
        _fields_ = [("code", c_uint8), ("bits", c_uint8), ("lanes", c_uint16)]

    class DLTensor(ctypes.Structure):
        _fields_ = [
            ("data", c_void_p),
            ("device", DLDevice),
            ("ndim", c_int32),
            ("dtype", DLDataType),
            ("shape", POINTER(c_int64)),
            ("strides", POINTER(c_int64)),
            ("byte_offset", c_uint64),
        ]

    class DLManagedTensor(ctypes.Structure):
        _fields_ = [
            ("dl_tensor", DLTensor),
            ("manager_ctx", c_void_p),
            ("deleter", c_void_p),
        ]

    class DLPackVersion(ctypes.Structure):
        _fields_ = [("major", c_uint32), ("minor", c_uint32)]

    class DLManagedTensorVersioned(ctypes.Structure):
        _fields_ = [
            ("version", DLPackVersion),
            ("manager_ctx", c_void_p),
            ("deleter", c_void_p),
            ("flags", c_uint64),
            ("dl_tensor", DLTensor),
        ]

    return c_int64, DLTensor, DLManagedTensor, DLManagedTensorVersioned


def _pycapsule(address, name):
    import ctypes

    new_cap = ctypes.pythonapi.PyCapsule_New
    new_cap.restype = ctypes.py_object
    new_cap.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_void_p]
    return new_cap(ctypes.c_void_p(address), name, None)


def _owned_tensor(arr, keep, c_int64, tensor_t):
    """Build a DLTensor value (nested ctypes structs copy, so assign the result)."""
    import ctypes

    tensor = tensor_t()
    shape = (c_int64 * 1)(int(arr.shape[0]))
    strides = (c_int64 * 1)(1)
    tensor.data = arr.__array_interface__["data"][0]
    tensor.device.device_type = 1  # kDLCPU
    tensor.device.device_id = 0
    tensor.ndim = 1
    tensor.dtype.code = 2  # kDLFloat
    tensor.dtype.bits = 64
    tensor.dtype.lanes = 1
    tensor.shape = ctypes.cast(shape, ctypes.POINTER(c_int64))
    tensor.strides = ctypes.cast(strides, ctypes.POINTER(c_int64))
    tensor.byte_offset = 0
    keep.extend((shape, strides, arr))
    return tensor


def _v1_capsule(arr, flags, keep):
    import ctypes

    c_int64, tensor_t, _, managed_t = _dl_types()
    managed = managed_t()
    managed.version.major = 1
    managed.version.minor = 0
    managed.flags = flags
    managed.deleter = None
    managed.dl_tensor = _owned_tensor(arr, keep, c_int64, tensor_t)
    keep.append(managed)
    return _pycapsule(ctypes.addressof(managed), b"dltensor_versioned")


def _v0_capsule(arr, keep):
    import ctypes

    c_int64, tensor_t, managed_t, _ = _dl_types()
    managed = managed_t()
    managed.deleter = None
    managed.dl_tensor = _owned_tensor(arr, keep, c_int64, tensor_t)
    keep.append(managed)
    return _pycapsule(ctypes.addressof(managed), b"dltensor")


class _CopiedV1Producer:
    """DLPack v1.0 producer that records copy=False and sets IS_COPIED."""

    def __init__(self, n):
        self.arr = np.zeros(n, dtype=np.float64)
        self.keep = []
        self.calls = []

    def __dlpack_device__(self):
        return (1, 0)

    def __dlpack__(self, *args, **kwargs):
        self.calls.append(kwargs)
        # DLPACK_FLAG_BITMASK_IS_COPIED == 1 << 1
        return _v1_capsule(self.arr, 2, self.keep)


class _V08Producer:
    """v0.8-only producer: TypeError on max_version=/copy=, then a dltensor capsule."""

    def __init__(self, arr):
        self.arr = arr
        self.keep = []

    def __dlpack_device__(self):
        return (1, 0)

    def __dlpack__(self, *args, **kwargs):
        if args or kwargs:
            raise TypeError("v0.8 producer does not accept max_version or copy")
        return _v0_capsule(self.arr, self.keep)


class _V08ReadOnlyBuffer(_V08Producer):
    """Read-only buffer-protocol view of a v0.8 tensor (PEP 688 on 3.12+)."""

    def __init__(self, n):
        super().__init__(np.zeros(n, dtype=np.float64))
        self._raw = self.arr.tobytes()

    def __buffer__(self, flags):
        return memoryview(self._raw)


class _RoV08Array(np.ndarray):
    """Read-only ndarray whose __dlpack__ exports only DLPack v0.8."""

    def __new__(cls, n):
        obj = np.zeros(n, dtype=np.float64).view(cls)
        obj.keep = []
        obj.flags.writeable = False
        return obj

    def __dlpack_device__(self):
        return (1, 0)

    def __dlpack__(self, *args, **kwargs):
        if args or kwargs:
            raise TypeError("v0.8 producer does not accept max_version or copy")
        return _v0_capsule(self, self.keep)


def _as_numpy_result(arr):
    if isinstance(arr, DLPackBuffer):
        return np.from_dlpack(arr)
    return np.asarray(arr)


def test_into_rejects_copied_v1_and_checks_copy_false():
    """In-place import must request copy=False and refuse IS_COPIED tensors."""
    prod = _CopiedV1Producer(4)
    with pytest.raises(ValueError, match="copied"):
        gauss_jacobi_into(4, 0.0, 0.0, prod, np.zeros(4, dtype=np.float64))
    assert prod.calls
    assert prod.calls[0].get("copy") is False
    assert prod.calls[0].get("max_version") == (1, 0)


def test_into_rejects_readonly_and_unverified_v08():
    """v0.8 has no writability flags; refuse read-only and buffer-less producers."""
    with pytest.raises(ValueError, match="v0.8"):
        gauss_jacobi_into(4, 0.0, 0.0, _V08Producer(np.zeros(4)), np.zeros(4))
    with pytest.raises(ValueError, match="v0.8"):
        gauss_jacobi_into(4, 0.0, 0.0, _V08ReadOnlyBuffer(4), np.zeros(4))

    import gauss_jacobi_quad._core as core

    ro = _RoV08Array(4)
    assert memoryview(ro).readonly
    with pytest.raises(ValueError, match="v0.8"):
        core.rule_into_dlpack(4, 0.0, 0.0, ro, np.zeros(4, dtype=np.float64))


def test_into_length_mismatch_reports_nonzero_lengths():
    with pytest.raises(ValueError) as exc:
        gauss_jacobi_into(5, 0.0, 0.0, np.zeros(7), np.zeros(11))
    msg = str(exc.value)
    assert "len=7" in msg
    assert "len=11" in msg
    assert "npts=5" in msg
    assert "len=0" not in msg


def test_numpy_cpu_results_are_writable(monkeypatch):
    """xp=np and CPU device stay writable, including the NumPy < 2.3 fallback."""
    import gauss_jacobi_quad as gj

    n = 8
    for kwargs in (
        {},
        {"xp": np},
        {"device": "cpu"},
        {"device": (1, 0)},
        {"xp": np, "device": "cpu"},
    ):
        x, w = gauss_jacobi(n, 0.0, 0.0, **kwargs)
        _assert_writable_f64(x, w, n)

    x, w = gauss_jacobi(n, 0.0, 0.0)
    for kwargs in (
        {"xp": np},
        {"device": "cpu"},
        {"device": (1, 0)},
        {"xp": np, "device": "cpu"},
    ):
        xs, ws = gauss_jacobi_scale(x, w, 0.0, 0.0, 0.0, 1.0, **kwargs)
        _assert_writable_f64(xs, ws, n)

    monkeypatch.setattr(gj, "_NUMPY_DLPACK_WRITABLE", False)
    x, w = gauss_jacobi(n, 0.0, 0.0, xp=np)
    _assert_writable_f64(x, w, n)
    x, w = gauss_jacobi(n, 0.0, 0.0, device="cpu")
    _assert_writable_f64(x, w, n)
    x, w = gauss_jacobi(n, 0.0, 0.0, device=(1, 0))
    _assert_writable_f64(x, w, n)
    base_x, base_w = gauss_jacobi(n, 0.0, 0.0)
    xs, ws = gauss_jacobi_scale(base_x, base_w, 0.0, 0.0, -1.0, 1.0, xp=np)
    _assert_writable_f64(xs, ws, n)
    xs, ws = gauss_jacobi_scale(base_x, base_w, 0.0, 0.0, -1.0, 1.0, device="cpu")
    _assert_writable_f64(xs, ws, n)


def test_scale_accepts_dlpack_buffer_with_list_or_float32():
    xb, wb = gauss_jacobi_dlpack(8, 0.5, 0.25)
    x_np = np.array(np.from_dlpack(xb), dtype=np.float64, copy=True)
    w_np = np.array(np.from_dlpack(wb), dtype=np.float64, copy=True)
    xs_ref, ws_ref = gauss_jacobi_scale(x_np, w_np, 0.5, 0.25, 0.0, 2.0)

    xs, ws = gauss_jacobi_scale(xb, w_np.tolist(), 0.5, 0.25, 0.0, 2.0)
    assert np.allclose(_as_numpy_result(xs), xs_ref)
    assert np.allclose(_as_numpy_result(ws), ws_ref)

    xs, ws = gauss_jacobi_scale(xb, w_np.astype(np.float32), 0.5, 0.25, 0.0, 2.0)
    assert _as_numpy_result(xs).shape == (8,)
    assert np.allclose(_as_numpy_result(xs), xs_ref)
    assert np.allclose(_as_numpy_result(ws), ws_ref)


def test_into_gpu_error_names_gauss_jacobi_into():
    class _FakeCudaDst:
        def __dlpack_device__(self):
            return (2, 0)

        def __dlpack__(self, **kwargs):
            raise AssertionError("__dlpack__ must not be invoked on GPU tensor")

    with pytest.raises(ValueError, match="gauss_jacobi_into") as exc:
        gauss_jacobi_into(4, 0.0, 0.0, _FakeCudaDst(), np.zeros(4))
    assert "gauss_jacobi_scale" not in str(exc.value)
    assert "silent GPU-to-CPU" in str(exc.value)


def test_bad_dlpack_tuple_elements_are_rejected():
    """PyLong_AsLong failures and wide device types must not be truncated away."""
    import gauss_jacobi_quad._core as core

    buf, _wb = gauss_jacobi_dlpack(4, 0.0, 0.0)
    with pytest.raises(TypeError):
        buf.__dlpack__(max_version=("bad", 0))
    with pytest.raises(TypeError):
        buf.__dlpack__(max_version=(0, "bad"))
    with pytest.raises(TypeError):
        buf.__dlpack__(dl_device=("bad", 0))
    with pytest.raises(TypeError):
        buf.__dlpack__(dl_device=(1, "bad"))

    class _BadDevice:
        def __init__(self, dev):
            self._dev = dev

        def __dlpack_device__(self):
            return self._dev

        def __dlpack__(self, **kwargs):
            raise AssertionError("export must not run after a bad device tuple")

    w = np.zeros(4, dtype=np.float64)
    with pytest.raises(TypeError):
        core.rule_into_dlpack(4, 0.0, 0.0, _BadDevice(("bad", 0)), w)
    with pytest.raises(TypeError):
        core.rule_into_dlpack(4, 0.0, 0.0, _BadDevice((1, "bad")), w)
    with pytest.raises(TypeError):
        gauss_jacobi_into(4, 0.0, 0.0, _BadDevice(("bad", 0)), w)

    wide = _BadDevice((1 << 33, 0))
    with pytest.raises((ValueError, OverflowError)):
        core.rule_into_dlpack(4, 0.0, 0.0, wide, w)
    with pytest.raises(ValueError, match="gauss_jacobi_into") as exc:
        gauss_jacobi_into(4, 0.0, 0.0, wide, w)
    assert "gauss_jacobi_scale" not in str(exc.value)

    # Low 32 bits are kDLCPU; a truncating cast would accept this device.
    disguised = _BadDevice((1 + (1 << 32), 0))
    with pytest.raises((ValueError, OverflowError)):
        core.rule_into_dlpack(4, 0.0, 0.0, disguised, w)


def test_scale_handles_readonly_numpy_and_buffer_error(monkeypatch):
    """Read-only NumPy inputs work on both NumPy >= 2.1 and NumPy < 2.1."""
    import gauss_jacobi_quad as gjq

    x, w = gauss_jacobi(8, 0.5, 0.25)
    xref, wref = gauss_jacobi_scale(x, w, 0.5, 0.25, 0.0, 2.0)

    x_ro = x.copy()
    w_ro = w.copy()
    x_ro.flags.writeable = False
    w_ro.flags.writeable = False
    xs, ws = gauss_jacobi_scale(x_ro, w_ro, 0.5, 0.25, 0.0, 2.0)
    assert np.allclose(xs, xref)
    assert np.allclose(ws, wref)

    # Simulate NumPy < 2.1 raising BufferError on read-only __dlpack__ export
    real_scale_dlpack = gjq._core.scale_dlpack

    def _ro_rejecting_scale_dlpack(x_in, w_in, *args):
        for arr in (x_in, w_in):
            if isinstance(arr, np.ndarray) and not arr.flags.writeable:
                raise BufferError("Cannot export readonly array via DLPack")
        return real_scale_dlpack(x_in, w_in, *args)

    monkeypatch.setattr(gjq._core, "scale_dlpack", _ro_rejecting_scale_dlpack)
    monkeypatch.setattr(gjq, "_NUMPY_DLPACK_WRITABLE", False)

    xs2, ws2 = gauss_jacobi_scale(x_ro, w_ro, 0.5, 0.25, 0.0, 2.0)
    assert xs2.flags.writeable and ws2.flags.writeable
    assert np.allclose(xs2, xref)
    assert np.allclose(ws2, wref)

    xb, _ = gauss_jacobi_dlpack(8, 0.5, 0.25)
    xs3, ws3 = gauss_jacobi_scale(xb, w.tolist(), 0.5, 0.25, 0.0, 2.0)
    assert isinstance(xs3, DLPackBuffer) and isinstance(ws3, DLPackBuffer)
    assert np.allclose(np.from_dlpack(xs3), xref)
    assert np.allclose(np.from_dlpack(ws3), wref)

    xs4, ws4 = gauss_jacobi_scale(xb, w.tolist(), 0.5, 0.25, 0.0, 2.0, xp=np)
    assert xs4.flags.writeable and ws4.flags.writeable
    assert np.allclose(xs4, xref)
    assert np.allclose(ws4, wref)


def test_gauss_lobatto_exactness_writable_and_dlpack(monkeypatch):
    """Endpoints, even moments through degree 2n-4, and the NumPy/DLPack paths."""
    import gauss_jacobi_quad as gj

    for n in (2, 3, 4, 32, 100):
        x, w = gauss_lobatto(n)
        assert x.shape == (n,) and w.shape == (n,)
        assert x[0] == pytest.approx(-1.0)
        assert x[-1] == pytest.approx(1.0)
        assert np.all(np.diff(x) > 0.0)
        assert np.allclose(x, -x[::-1], rtol=0.0, atol=1e-15)
        assert np.allclose(w, w[::-1], rtol=0.0, atol=1e-15)
        assert float(np.sum(w)) == pytest.approx(2.0)
        if n == 2:
            assert np.allclose(w, [1.0, 1.0])
        if n == 3:
            assert np.allclose(x, [-1.0, 0.0, 1.0])
            assert np.allclose(w, [1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0])
        if n == 4:
            s = 1.0 / math.sqrt(5.0)
            assert np.allclose(x, [-1.0, -s, s, 1.0])
            assert np.allclose(w, [1.0 / 6.0, 5.0 / 6.0, 5.0 / 6.0, 1.0 / 6.0])
        max_even = 2 * n - 4
        atol = 1e-10 if n <= 32 else 1e-5
        for p in range(0, max_even + 1, 2):
            exact = 2.0 / (p + 1)
            quad = float(np.dot(w, np.power(x, p)))
            assert abs(quad - exact) <= atol * max(1.0, abs(exact)), (n, p, quad, exact)

    with pytest.raises(ValueError):
        gauss_lobatto(1)

    for kwargs in ({"xp": np}, {"xp": np, "device": "cpu"}):
        x, w = gauss_lobatto(8, **kwargs)
        _assert_writable_f64(x, w, 8)

    monkeypatch.setattr(gj, "_NUMPY_DLPACK_WRITABLE", False)
    x, w = gauss_lobatto(8, xp=np)
    _assert_writable_f64(x, w, 8)

    xb, wb = gauss_lobatto(8, xp="dlpack")
    assert isinstance(xb, DLPackBuffer) and isinstance(wb, DLPackBuffer)
    assert int(xb.size) == 8 and int(wb.size) == 8


def _reference_rules():
    """Rules of the 60-digit reference file, each with its rows."""
    root = Path(__file__).resolve().parents[2]
    with (root / "test" / "data" / "reference_rules.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    keys = ("n", "alpha", "beta", "ends")
    for key, group in itertools.groupby(rows, lambda row: tuple(row[k] for k in keys)):
        yield pytest.param(key, list(group), id="-".join(key))


@pytest.mark.parametrize("key, rows", list(_reference_rules()))
def test_ends_match_the_references(key, rows):
    """One spacing of the rounded reference, and two units for the logarithm.

    The logarithm is a sum of two terms, each rounded at the size of the result
    or at that of 1.
    """
    n, alpha, beta, ends = int(key[0]), float(key[1]), float(key[2]), key[3]
    at = np.array([int(row["node"]) for row in rows]) - 1

    def ref(name):
        return np.array([float(row[name]) for row in rows])

    if np.all(np.isfinite(ref("weight"))):
        rule = gauss_jacobi_ends(n, alpha, beta, ends)
        weight = ref("weight")
        assert np.all(np.abs(rule.weights[at] - weight) <= np.spacing(weight))
    else:
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi_ends(n, alpha, beta, ends)
        assert _status_code(ei.value) == GJP_ERR_BOUNDS
        rule = gauss_jacobi_ends(n, alpha, beta, ends, weights=False)
        assert rule.weights is None
    for got, name in (
        (rule.nodes, "x"),
        (rule.one_minus_x, "one_minus_x"),
        (rule.one_plus_x, "one_plus_x"),
    ):
        assert got.shape == (n,)
        assert np.all(np.abs(got[at] - ref(name)) <= np.spacing(np.abs(ref(name))))
    log_weight = ref("log_weight")
    bound = 2.0 * np.finfo(float).eps * np.maximum(1.0, np.abs(log_weight))
    assert np.all(np.abs(rule.log_weights[at] - log_weight) <= bound)


def test_barycentric_weights_interpolate():
    """The interpolant through n nodes reproduces a polynomial of degree n - 1."""
    n = 12
    eps = np.finfo(float).eps
    t = np.linspace(-0.97, 0.98, 41)
    coef = np.arange(1.0, n + 1.0)
    for ends in ("none", "left", "right", "both"):
        rule = gauss_jacobi_ends(n, 0.5, -0.25, ends)
        u = rule.barycentric_weights
        assert np.max(np.abs(u)) == 1.0 and u[-1] > 0.0
        assert np.all(u[:-1] * u[1:] < 0.0)
        c = u / (t[:, None] - rule.nodes)
        value = c @ np.polyval(coef, rule.nodes) / np.sum(c, axis=1)
        # Error of the second barycentric formula (Higham 2004,
        # doi:10.1093/imanum/24.4.547) with the Lebesgue function at t, plus that
        # of Horner's rule. Rounding the nodes changes a weight by eps over each
        # distance.
        gap = np.abs(rule.nodes[:, None] - rule.nodes) + np.diag(np.full(n, np.inf))
        shift = np.max(np.sum(eps / gap, axis=1))
        lebesgue = np.sum(np.abs(c), axis=1) / np.abs(np.sum(c, axis=1))
        bound = ((5 * n + 3) * eps + 2.0 * shift) * lebesgue * np.sum(coef)
        assert np.all(np.abs(value - np.polyval(coef, t)) <= bound)


def test_radau_and_lobatto_names():
    s = math.sqrt(6.0)
    x, w = gauss_radau(3)
    tol = 4.0 * np.finfo(float).eps
    np.testing.assert_allclose(x, [-1.0, (1.0 - s) / 5.0, (1.0 + s) / 5.0], rtol=tol)
    np.testing.assert_allclose(
        w, [2.0 / 9.0, (16.0 + s) / 18.0, (16.0 - s) / 18.0], rtol=tol
    )
    for end in ("left", "right"):
        rule = gauss_jacobi_ends(7, 0.5, -0.5, end)
        x, w = gauss_radau(7, 0.5, -0.5, end=end)
        assert np.array_equal(x, rule.nodes) and np.array_equal(w, rule.weights)
    assert gauss_radau(7, end="left")[0][0] == -1.0
    assert gauss_radau(7, end="right")[0][-1] == 1.0
    with pytest.raises(ValueError, match="'both'"):
        gauss_radau(3, end="both")

    rule = gauss_jacobi_ends(7, 0.5, -0.5, "both")
    x, w = gauss_lobatto(7, 0.5, -0.5)
    assert np.array_equal(x, rule.nodes) and np.array_equal(w, rule.weights)
    x, w = gauss_lobatto(7, 0.5, -0.5, method="gst")
    assert np.array_equal(x, rule.nodes) and np.array_equal(w, rule.weights)
    with pytest.raises(ValueError, match="alpha = beta = 0"):
        gauss_lobatto(7, 0.5, -0.5, method="glr")
    x, w = gauss_lobatto(7, method="gst")
    xr, wr = gauss_lobatto(7, method="glr")
    np.testing.assert_allclose(xr, x, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(wr, w, rtol=1e-14)


def test_ends_arrays_and_status(monkeypatch):
    import gauss_jacobi_quad as gj

    rule = gauss_jacobi_ends(8, 0.0, 0.0, "both")
    assert isinstance(rule, JacobiRule)
    assert rule.one_minus_x[-1] == 0.0 and rule.one_plus_x[0] == 0.0
    _assert_writable_f64(rule.nodes, rule.weights, 8)
    _assert_writable_f64(rule.log_weights, rule.barycentric_weights, 8)

    raw = gauss_jacobi_ends(8, 0.0, 0.0, "both", weights=False, xp="dlpack")
    assert raw.weights is None
    others = [buf for buf in raw if buf is not None]
    assert len(others) == 5
    assert all(isinstance(buf, DLPackBuffer) and buf.size == 8 for buf in others)

    monkeypatch.setattr(gj, "_NUMPY_DLPACK_WRITABLE", False)
    copied = gauss_jacobi_ends(8, 0.0, 0.0, "both")
    for old, new in zip(rule, copied):
        assert np.array_equal(old, new) and new.flags.writeable

    for args, status in (
        ((0, 0.0, 0.0), GJP_ERR_NPTS),
        ((1, 0.0, 0.0, "both"), GJP_ERR_NPTS),
        ((3, -1.0, 0.0), GJP_ERR_ALPHA),
        ((3, 0.0, math.nan, "left"), GJP_ERR_BETA),
        ((3, 0.0, 0.0, "top"), GJP_ERR_ENDS),
        ((3, 1e61, 0.0), GJP_ERR_BOUNDS),
    ):
        with pytest.raises(GaussJacobiError) as ei:
            gauss_jacobi_ends(*args)
        assert _status_code(ei.value) == status, args
    assert status_string(GJP_ERR_ENDS) == "ends must be none, left, right or both"


def test_gst_is_the_policy_for_jacobi_weights():
    x, w = gauss_jacobi(40, -0.5, 0.3, method="gst")
    xa, wa = gauss_jacobi(40, -0.5, 0.3)
    assert np.array_equal(x, xa) and np.array_equal(w, wa)
