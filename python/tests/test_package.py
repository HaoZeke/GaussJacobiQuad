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

import importlib.util
import math
import sys

import numpy as np
import pytest
from gauss_jacobi_quad import (
    GJP_ERR_ALPHA,
    GJP_ERR_BETA,
    GJP_ERR_BOGAERT_AB,
    GJP_ERR_BOUNDS,
    GJP_OK,
    DLPackBuffer,
    GaussJacobiError,
    __version__,
    gauss_jacobi,
    gauss_jacobi_dlpack,
    gauss_jacobi_into,
    gauss_jacobi_scale,
    gauss_jacobi_scale_dlpack,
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
    assert __version__ == "0.4.0"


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
    x, w = gauss_jacobi(32, 0.0, 0.0, method="bogaert")
    assert x.shape == (32,) and np.all(w > 0)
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
