# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""GaussJacobiQuad Python package -- CPython extension over ISO_C_BINDING + DLPack v1.0.

Primary path: extension module ``gauss_jacobi_quad._core`` (multi-phase init,
Stable ABI 3.9 + free-threading aware) producing 64-byte aligned zero-copy
DLPack v1.0 / v0.8 buffers (``DLPackBuffer``) that interoperate directly with
NumPy, PyTorch, JAX, CuPy, and any Python Array API / GPU framework.
``gauss_lobatto`` and ``gauss_radau`` are the rules with both ends or one end of
[-1, 1] as nodes. ``gauss_jacobi_ends`` is the general entry: next to nodes and
weights it has 1-x, 1+x, the logarithm of the weights and barycentric weights.
"""

from __future__ import annotations

from typing import Any, NamedTuple, Optional, Tuple

import numpy as np
from gauss_jacobi_quad import _core

__version__ = getattr(_core, "__version__", "0.5.1")

GJP_OK = _core.GJP_OK
GJP_ERR_NPTS = _core.GJP_ERR_NPTS
GJP_ERR_ALPHA = _core.GJP_ERR_ALPHA
GJP_ERR_BETA = _core.GJP_ERR_BETA
GJP_ERR_METHOD = _core.GJP_ERR_METHOD
GJP_ERR_BOGAERT_AB = _core.GJP_ERR_BOGAERT_AB
GJP_ERR_BOGAERT_N = _core.GJP_ERR_BOGAERT_N
GJP_ERR_BOUNDS = _core.GJP_ERR_BOUNDS
GJP_ERR_ENDS = _core.GJP_ERR_ENDS

GaussJacobiError = _core.GaussJacobiError
DLPackBuffer = _core.DLPackBuffer
status_string = _core.status_string

# Host-accessible DLPack device type codes:
# kDLCPU (1), kDLCUDAHost (3), kDLROCMHost (11), kDLCUDAManaged (13).
_HOST_DLPACK_DEVICE_TYPES = frozenset((1, 3, 11, 13))


def _numpy_version_tuple() -> Tuple[int, int]:
    parts = np.__version__.split(".")
    try:
        return (int(parts[0]), int(parts[1]))
    except (IndexError, ValueError):
        return (0, 0)


# NumPy >= 2.3 imports DLPack v1.0 ("dltensor_versioned", flags=0) as a
# writable zero-copy ndarray. Older NumPy (1.22..2.2) marks from_dlpack views
# read-only, so the default NumPy fast path uses _core.rule_buf / writable
# conversion there to preserve x.flags.writeable.
_NUMPY_DLPACK_WRITABLE = hasattr(np, "from_dlpack") and _numpy_version_tuple() >= (2, 3)


def _is_cpu_device(device: Any) -> bool:
    if device is None:
        return True
    if isinstance(device, str):
        return device.lower() in ("cpu", "cpu:0")
    if isinstance(device, tuple) and len(device) == 2:
        return int(device[0]) == 1 and int(device[1]) == 0
    dev_type = getattr(device, "type", None)
    if isinstance(dev_type, str):
        return dev_type.lower() == "cpu"
    return False


def _resolve_from_dlpack(xp: Any):
    fn = getattr(xp, "from_dlpack", None)
    if callable(fn):
        return fn
    # Older JAX exposes jax.dlpack.from_dlpack instead of jnp.from_dlpack
    mod_name = getattr(xp, "__name__", "")
    if mod_name.startswith("jax"):
        import jax.dlpack as jax_dlpack

        return jax_dlpack.from_dlpack
    raise TypeError(f"Array namespace {xp!r} does not expose from_dlpack")


def _requests_numpy_cpu(xp: Any, device: Any) -> bool:
    return (xp is None or xp is np) and _is_cpu_device(device)


def _copy_dlpack_buffer(buf: Any) -> np.ndarray:
    """Copy a ``DLPackBuffer`` into a writable ndarray without ``np.from_dlpack``."""
    import ctypes

    n = int(buf.size)
    out = np.empty(n, dtype=np.float64)
    if n:
        ctypes.memmove(out.ctypes.data, int(buf.data_ptr), n * 8)
    return out


def _writable_numpy_from_dlpack(buf: Any) -> np.ndarray:
    """Import one DLPack producer as a writable float64 ndarray.

    NumPy >= 2.3 can take a zero-copy writable view. NumPy 1.22..2.2 marks
    ``from_dlpack`` read-only, so that path copies. NumPy 1.20..1.21 has no
    ``from_dlpack``; ``DLPackBuffer`` is copied from its ``_core`` address.
    """
    if _NUMPY_DLPACK_WRITABLE:
        return np.from_dlpack(buf)
    if hasattr(np, "from_dlpack"):
        return np.array(np.from_dlpack(buf), dtype=np.float64, copy=True)
    if isinstance(buf, DLPackBuffer):
        return _copy_dlpack_buffer(buf)
    raise TypeError(
        "NumPy 1.20-1.21 cannot import a DLPack producer that is not a DLPackBuffer"
    )


def _import_dlpack_buf(buf: Any, xp: Any, device: Any = None) -> Any:
    if xp == "dlpack":
        if not _is_cpu_device(device):
            raise ValueError(
                "xp='dlpack' returns CPU-resident DLPackBuffer; "
                f"cannot place on device={device!r}"
            )
        return buf

    if _requests_numpy_cpu(xp, device):
        return _writable_numpy_from_dlpack(buf)

    if xp is None:
        raise ValueError(
            "Pass xp=<framework> (for example xp=torch, xp=jax.numpy, or xp=cupy) "
            f"when requesting non-CPU device={device!r}"
        )

    from_dlpack = _resolve_from_dlpack(xp)

    # Try Array API 2023.12+ / JAX / NumPy 2.1+ device-aware from_dlpack first
    if device is not None:
        try:
            return from_dlpack(buf, device=device)
        except (TypeError, BufferError, ValueError, RuntimeError):
            pass

    mod_name = getattr(xp, "__name__", "")
    try:
        arr = from_dlpack(buf)
    except (BufferError, ValueError, RuntimeError):
        # GPU-only namespaces (e.g. cupy) reject CPU DLPack capsules on from_dlpack;
        # honor the caller's explicit xp request via an explicit host->device upload.
        asarray = getattr(xp, "asarray", None)
        if not callable(asarray):
            raise
        if not (isinstance(buf, DLPackBuffer) or hasattr(np, "from_dlpack")):
            raise
        cpu_arr = _writable_numpy_from_dlpack(buf)
        if device is not None:
            if mod_name.startswith("cupy") and hasattr(xp, "cuda"):
                dev_id = device
                if isinstance(dev_id, str) and dev_id.startswith("cuda:"):
                    dev_id = int(dev_id.split(":", 1)[1])
                elif isinstance(dev_id, str) and dev_id == "cuda":
                    dev_id = 0
                elif isinstance(dev_id, tuple) and len(dev_id) == 2:
                    dev_id = int(dev_id[1])
                with xp.cuda.Device(dev_id):
                    return asarray(cpu_arr)
            try:
                return asarray(cpu_arr, device=device)
            except TypeError:
                arr = asarray(cpu_arr)
        else:
            return asarray(cpu_arr)

    if device is None:
        return arr

    if _is_cpu_device(device):
        dev_fn = getattr(arr, "__dlpack_device__", None)
        if isinstance(arr, np.ndarray) or (callable(dev_fn) and int(dev_fn()[0]) == 1):
            return arr

    # Explicit post-import placement (e.g. torch.Tensor.to, jax.device_put)
    to_method = getattr(arr, "to", None)
    if callable(to_method):
        return to_method(device=device)

    if mod_name.startswith("jax"):
        import jax

        return jax.device_put(arr, device)

    asarray = getattr(xp, "asarray", None)
    if callable(asarray):
        try:
            return asarray(arr, device=device)
        except TypeError:
            pass
    raise TypeError(f"Could not place array from {xp!r} onto device={device!r}")


def _check_host_dlpack_device(
    obj: Any, name: str, api: str = "gauss_jacobi_scale"
) -> None:
    dev_fn = getattr(obj, "__dlpack_device__", None)
    if not callable(dev_fn):
        return
    dev_type, dev_id = dev_fn()
    # Non-integers (for example "bad") are reported by the C consumer, which
    # checks each tuple element with PyLong_AsLong. Truncating here would hide
    # device types that do not fit in int32.
    try:
        dev_type_i = int(dev_type)
    except (TypeError, ValueError):
        return
    if dev_type_i not in _HOST_DLPACK_DEVICE_TYPES:
        raise ValueError(
            f"{api} requires host CPU/pinned tensors for {name}; "
            f"got dl_device=({dev_type}, {dev_id}). Move to CPU explicitly first "
            "(silent GPU-to-CPU transfers are disabled)."
        )


def _numpy_from_dlpack_producer(obj: Any) -> np.ndarray:
    """Turn a ``__dlpack__`` object NumPy cannot array-cast into an ndarray."""
    if isinstance(obj, DLPackBuffer) or hasattr(np, "from_dlpack"):
        return _writable_numpy_from_dlpack(obj)
    raise TypeError(
        "cannot convert DLPack producer to an array without numpy.from_dlpack"
    )


def _coerce_scale_input(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj
    if isinstance(obj, DLPackBuffer) or (
        hasattr(obj, "__dlpack__") and not hasattr(obj, "__array__")
    ):
        return _numpy_from_dlpack_producer(obj)
    return obj


def _fill_dlpack_buffer(buf: Any, arr: np.ndarray) -> None:
    import ctypes

    src = np.ascontiguousarray(arr, dtype=np.float64)
    n = int(buf.size)
    if n:
        ctypes.memmove(int(buf.data_ptr), int(src.ctypes.data), n * 8)


def _dlpack_buffers_from_arrays(x_np: np.ndarray, w_np: np.ndarray) -> Tuple[Any, Any]:
    """Own ``DLPackBuffer`` copies when NumPy itself cannot export ``__dlpack__``."""
    n = int(x_np.shape[0])
    xb, wb = _core.rule_dlpack(n, 0.0, 0.0, None)
    _fill_dlpack_buffer(xb, x_np)
    _fill_dlpack_buffer(wb, w_np)
    return xb, wb


def _place_numpy_on_xp(arr: np.ndarray, xp: Any, device: Any) -> Any:
    asarray = getattr(xp, "asarray", None)
    if not callable(asarray):
        raise TypeError(
            f"Array namespace {xp!r} does not expose asarray or from_dlpack"
        )
    out = None
    if device is not None:
        try:
            return asarray(arr, device=device)
        except TypeError:
            out = asarray(arr)
    else:
        out = asarray(arr)
    if device is None or _is_cpu_device(device):
        return out
    to_method = getattr(out, "to", None)
    if callable(to_method):
        return to_method(device=device)
    mod_name = getattr(xp, "__name__", "")
    if mod_name.startswith("jax"):
        import jax

        return jax.device_put(out, device)
    raise TypeError(f"Could not place array from {xp!r} onto device={device!r}")


def _finish_numpy_scale(
    x_np: np.ndarray, w_np: np.ndarray, xp: Any, device: Any
) -> Tuple[Any, Any]:
    """Honor ``xp`` / ``device`` for results computed without a DLPack consumer."""
    if _requests_numpy_cpu(xp, device):
        return x_np, w_np
    if xp == "dlpack":
        if not _is_cpu_device(device):
            raise ValueError(
                "xp='dlpack' returns CPU-resident DLPackBuffer; "
                f"cannot place on device={device!r}"
            )
        return _dlpack_buffers_from_arrays(x_np, w_np)
    if xp is None:
        raise ValueError(
            "Pass xp=<framework> (for example xp=torch, xp=jax.numpy, or xp=cupy) "
            f"when requesting non-CPU device={device!r}"
        )
    if hasattr(x_np, "__dlpack__") and hasattr(w_np, "__dlpack__"):
        return (
            _import_dlpack_buf(x_np, xp, device=device),
            _import_dlpack_buf(w_np, xp, device=device),
        )
    return _place_numpy_on_xp(x_np, xp, device), _place_numpy_on_xp(w_np, xp, device)


def _infer_namespace(obj: Any) -> Any:
    if isinstance(obj, DLPackBuffer):
        return "dlpack"
    if isinstance(obj, np.ndarray):
        return None
    ns_fn = getattr(obj, "__array_namespace__", None)
    if callable(ns_fn):
        return ns_fn()
    top = type(obj).__module__.split(".", 1)[0]
    if top == "torch":
        import torch

        return torch
    if top in ("jax", "jaxlib"):
        import jax.numpy as jnp

        return jnp
    if top == "cupy":
        import cupy

        return cupy
    return None


def gauss_jacobi_dlpack(
    npts: int,
    alpha: float,
    beta: float,
    method: Optional[str] = None,
) -> Tuple[Any, Any]:
    """Compute Gauss-Jacobi nodes and weights as 64-byte aligned DLPack v1.0 buffers.

    Returns a pair of ``DLPackBuffer`` objects exporting ``__dlpack__``
    (v1.0 ``"dltensor_versioned"`` and v0.8 ``"dltensor"``) and
    ``__dlpack_device__`` with zero Python boxing and zero NumPy dependency.
    """
    return _core.rule_dlpack(int(npts), float(alpha), float(beta), method)


def gauss_jacobi_into(
    npts: int,
    alpha: float,
    beta: float,
    x_out: Any,
    w_out: Any,
    method: Optional[str] = None,
) -> None:
    """Write Gauss-Jacobi nodes and weights directly into caller-owned DLPack buffers.

    Zero internal allocations; accepts any writable host-accessible 1-D contiguous
    ``float64`` ``__dlpack__`` buffer (NumPy, CPU PyTorch, ``DLPackBuffer``, or
    CUDA/ROCm pinned host memory such as ``torch.empty(n, dtype=torch.float64,
    pin_memory=True)`` for async GPU DMA). Rejects non-host GPU tensors and
    read-only buffers with ``ValueError``.
    """
    _check_host_dlpack_device(x_out, "x_out", "gauss_jacobi_into")
    _check_host_dlpack_device(w_out, "w_out", "gauss_jacobi_into")
    for name, dst in (("x_out", x_out), ("w_out", w_out)):
        flags = getattr(dst, "flags", None)
        if getattr(flags, "writeable", True) is False:
            raise ValueError(f"{name} must be a writable buffer")
    _core.rule_into_dlpack(int(npts), float(alpha), float(beta), x_out, w_out, method)


def gauss_jacobi_scale_dlpack(
    nodes: Any,
    weights: Any,
    alpha: float,
    beta: float,
    a: float,
    b: float,
) -> Tuple[Any, Any]:
    """Scale host-accessible 1-D contiguous float64 DLPack tensors onto ``[a, b]``.

    Consumes any ``__dlpack__`` producer directly without mutating inputs and
    returns newly owned 64-byte aligned ``DLPackBuffer`` outputs. Non-host GPU
    tensors raise ``ValueError`` (no silent GPU-to-CPU host copies).
    """
    _check_host_dlpack_device(nodes, "nodes")
    _check_host_dlpack_device(weights, "weights")
    return _core.scale_dlpack(
        nodes,
        weights,
        float(alpha),
        float(beta),
        float(a),
        float(b),
    )


def gauss_jacobi(
    npts: int,
    alpha: float,
    beta: float,
    method: Optional[str] = None,
    *,
    xp: Any = None,
    device: Any = None,
) -> Tuple[Any, Any]:
    """Compute Gauss-Jacobi nodes and weights via the C extension + DLPack v1.0.

    Parameters
    ----------
    npts, alpha, beta
        Rule size and Jacobi parameters (alpha, beta > -1).
    method
        None / "auto" for select_method_auto; or gst, rec, gw, algo665,
        algo665_dc, sturm, glr, bogaert (Legendre only).
    xp
        Optional Python Array API / tensor namespace (for example ``numpy``,
        ``torch``, ``jax.numpy``, ``cupy``) or ``"dlpack"`` to return raw
        ``DLPackBuffer`` objects. Defaults to NumPy via zero-copy DLPack v1.0.
    device
        Optional target device (for example ``"cuda"``, ``"cuda:0"``,
        ``torch.device("cuda")``, or a JAX device) used with ``xp`` for explicit
        GPU placement after zero-copy host import.

    Returns
    -------
    nodes, weights : 1-D float64 array/tensor of shape (npts,)
    """
    if _requests_numpy_cpu(xp, device):
        if _NUMPY_DLPACK_WRITABLE:
            x_buf, w_buf = _core.rule_dlpack(
                int(npts), float(alpha), float(beta), method
            )
            return np.from_dlpack(x_buf), np.from_dlpack(w_buf)
        # NumPy < 2.3, including 1.20-1.21 which has no np.from_dlpack.
        x_ba, w_ba = _core.rule_buf(int(npts), float(alpha), float(beta), method)
        return np.frombuffer(x_ba, dtype=np.float64), np.frombuffer(
            w_ba, dtype=np.float64
        )

    x_buf, w_buf = _core.rule_dlpack(int(npts), float(alpha), float(beta), method)
    return _import_dlpack_buf(x_buf, xp, device=device), _import_dlpack_buf(
        w_buf, xp, device=device
    )


def gauss_jacobi_scale(
    nodes: Any,
    weights: Any,
    alpha: float,
    beta: float,
    a: float,
    b: float,
    *,
    xp: Any = None,
    device: Any = None,
) -> Tuple[Any, Any]:
    """Map Gauss-Jacobi nodes and weights from [-1, 1] to [a, b].

    Nodes are one ties-to-even binary64 rounding of the real expression
    ``(b - a) / 2 * x + (a + b) / 2``. Weights are one ties-to-even
    binary64 rounding of ``w * H ** (alpha + beta + 1)``, where ``H`` is
    the binary64 half-width ``fl((b - a) / 2)``. A half-width that flushes
    to zero is treated as ``2**-1075``. ``x == -1`` is exactly ``a`` and
    ``x == 1`` is exactly ``b``. The mapped rule integrates
    ``(b - t) ** alpha * (t - a) ** beta * f(t)`` on ``[a, b]``.
    An invalid interval raises ``GaussJacobiError``.
    A non-finite scaled node or weight raises ``GaussJacobiError``.
    A weight factor that overflows on its own is not an error when the
    product with the weight is finite.

    Accepts any host-accessible 1-D ``__dlpack__`` producer (NumPy, CPU PyTorch,
    CPU JAX, ``DLPackBuffer``) zero-copy without mutating inputs, or plain
    Python sequences. Non-host GPU tensors raise ``ValueError`` (no silent
    GPU-to-CPU host copies). Pass ``xp`` / ``device`` for explicit placement.
    """
    _check_host_dlpack_device(nodes, "nodes")
    _check_host_dlpack_device(weights, "weights")

    # Infer caller namespace when xp is omitted
    out_xp = xp if xp is not None else _infer_namespace(nodes)

    # Zero-copy DLPack consumer fast path for host 1-D contiguous float64 tensors
    x_buf = None
    w_buf = None
    if hasattr(nodes, "__dlpack__") and hasattr(weights, "__dlpack__"):
        # Fast path when inputs are already 1-D contiguous float64
        x_ndim = getattr(nodes, "ndim", None)
        w_ndim = getattr(weights, "ndim", None)
        if x_ndim is not None and w_ndim is not None and (x_ndim != 1 or w_ndim != 1):
            raise TypeError("nodes and weights must be 1-d sequences")
        try:
            x_buf, w_buf = _core.scale_dlpack(
                nodes,
                weights,
                float(alpha),
                float(beta),
                float(a),
                float(b),
            )
        except (TypeError, ValueError, BufferError) as exc:
            msg = str(exc)
            # Re-raise contract errors; coerce dtype, stride, or readonly export cases
            if (
                "silent GPU-to-CPU" in msg
                or "same length" in msg
                or "1-D tensor" in msg
                or "1-d sequences" in msg
            ):
                raise

    if x_buf is None or w_buf is None:
        x_arr = np.ascontiguousarray(_coerce_scale_input(nodes), dtype=np.float64)
        w_arr = np.ascontiguousarray(_coerce_scale_input(weights), dtype=np.float64)
        if x_arr.ndim != 1 or w_arr.ndim != 1:
            raise TypeError("nodes and weights must be 1-d sequences")
        if x_arr.shape != w_arr.shape:
            raise ValueError("nodes and weights must have the same length")
        if (
            hasattr(x_arr, "__dlpack__")
            and hasattr(w_arr, "__dlpack__")
            and x_arr.flags.writeable
            and w_arr.flags.writeable
        ):
            x_buf, w_buf = _core.scale_dlpack(
                x_arr,
                w_arr,
                float(alpha),
                float(beta),
                float(a),
                float(b),
            )
        else:
            # NumPy 1.20-1.21 has no __dlpack__, and NumPy < 2.1 raises
            # BufferError exporting read-only arrays. Still honor xp/device.
            x_ba, w_ba = _core.scale_buf(
                x_arr.tobytes(),
                w_arr.tobytes(),
                float(alpha),
                float(beta),
                float(a),
                float(b),
            )
            return _finish_numpy_scale(
                np.frombuffer(x_ba, dtype=np.float64),
                np.frombuffer(w_ba, dtype=np.float64),
                out_xp,
                device,
            )

    return _import_dlpack_buf(x_buf, out_xp, device=device), _import_dlpack_buf(
        w_buf, out_xp, device=device
    )


class JacobiRule(NamedTuple):
    """Rule for the weight (1-x)^alpha (1+x)^beta, from ``gauss_jacobi_ends``.

    Every item is a 1-D float64 array of the length of the rule.
    """

    nodes: Any
    """Nodes in ascending order."""
    weights: Any
    """Weights, or None when they were not asked for."""
    one_minus_x: Any
    """1 - x to full relative accuracy, also where the node rounds to 1."""
    one_plus_x: Any
    """1 + x to full relative accuracy."""
    log_weights: Any
    """Natural logarithm of the weights. Neither overflows nor underflows."""
    barycentric_weights: Any
    """Weights of the barycentric interpolation formula at the nodes. Their signs
    alternate, the last is positive, and the largest magnitude is 1."""


# Values of enum gjp_ends in GaussJacobiQuadCInterp.h.
_ENDS = {"none": 0, "left": 1, "right": 2, "both": 3}


def gauss_jacobi_ends(
    npts: int,
    alpha: float,
    beta: float,
    ends: str = "none",
    *,
    weights: bool = True,
    xp: Any = None,
    device: Any = None,
) -> JacobiRule:
    """Compute a Gauss, Radau or Lobatto rule for a Jacobi weight on [-1, 1].

    Exact for polynomials of degree <= 2*npts - 1 less the number of fixed ends.

    Parameters
    ----------
    npts
        Number of nodes, the fixed ends included.
    alpha, beta
        Exponents of 1-x and 1+x, above -1 and at most 1e60.
    ends
        Ends of [-1, 1] that are nodes: "none" (Gauss), "left" or "right"
        (Radau), or "both" (Lobatto).
    weights
        False leaves ``weights`` out of the result. A rule with a weight above
        the float64 range is an error with ``weights=True``, and its other
        items, ``log_weights`` among them, are still available this way.
    xp, device
        As in ``gauss_jacobi``.

    Returns
    -------
    JacobiRule
        Named tuple with ``nodes``, ``weights``, ``one_minus_x``,
        ``one_plus_x``, ``log_weights`` and ``barycentric_weights``.
    """
    items = _core.ends_dlpack(
        int(npts), float(alpha), float(beta), _ENDS.get(ends, -1), bool(weights)
    )
    return JacobiRule(
        *(
            None if buf is None else _import_dlpack_buf(buf, xp, device=device)
            for buf in items
        )
    )


def gauss_radau(
    npts: int,
    alpha: float = 0.0,
    beta: float = 0.0,
    *,
    end: str = "left",
    xp: Any = None,
    device: Any = None,
) -> Tuple[Any, Any]:
    """Compute Gauss-Radau nodes and weights for a Jacobi weight on [-1, 1].

    Exact for polynomials of degree <= 2*npts - 2.

    Parameters
    ----------
    npts
        Number of nodes, the fixed one included.
    alpha, beta
        Exponents of 1-x and 1+x (0 for the Legendre weight).
    end
        "left" for a node at -1, "right" for a node at 1.
    xp, device
        As in ``gauss_jacobi``.

    Returns
    -------
    nodes, weights : 1-D float64 array/tensor of shape (npts,)
    """
    if end not in ("left", "right"):
        raise ValueError(f"end must be 'left' or 'right', not {end!r}")
    result = gauss_jacobi_ends(npts, alpha, beta, end, xp=xp, device=device)
    return result.nodes, result.weights


def gauss_lobatto(
    npts: int,
    alpha: float = 0.0,
    beta: float = 0.0,
    *,
    method: Optional[str] = None,
    xp: Any = None,
    device: Any = None,
) -> Tuple[Any, Any]:
    """Compute Gauss-Lobatto nodes and weights for a Jacobi weight on [-1, 1].

    Exact for polynomials of degree <= 2*npts - 3. Endpoints are -1 and 1.
    The default exponents give the Gauss-Lobatto-Legendre rule.

    Parameters
    ----------
    npts
        Number of nodes. Must be >= 2.
    alpha, beta
        Exponents of 1-x and 1+x.
    method
        None / "auto" / "gst" for the O(n) rule of ``gauss_jacobi_ends``. For
        ``alpha = beta = 0`` also rec, gw, algo665, algo665_dc, sturm or glr,
        which computes the interior nodes. Bogaert is rejected (the interior
        parameters are not Legendre).
    xp
        Optional Python Array API / tensor namespace (for example ``numpy``,
        ``torch``, ``jax.numpy``, ``cupy``) or ``"dlpack"`` to return raw
        ``DLPackBuffer`` objects. Defaults to NumPy. NumPy < 2.3 uses a
        writable bytearray path because ``from_dlpack`` views are read-only.
    device
        Optional target device (for example ``"cuda"``, ``"cuda:0"``,
        ``torch.device("cuda")``, or a JAX device) used with ``xp`` for explicit
        GPU placement after zero-copy host import.

    Returns
    -------
    nodes, weights : 1-D float64 array/tensor of shape (npts,)
    """
    n = int(npts)
    if n < 2:
        raise ValueError("npts must be at least 2")
    if float(alpha) != 0.0 or float(beta) != 0.0:
        if method not in (None, "", "auto", "gst"):
            raise ValueError(
                f"method {method!r} is available for alpha = beta = 0 only; "
                "omit it for other exponents"
            )
        result = gauss_jacobi_ends(n, alpha, beta, "both", xp=xp, device=device)
        return result.nodes, result.weights
    if _requests_numpy_cpu(xp, device):
        if _NUMPY_DLPACK_WRITABLE:
            x_buf, w_buf = _core.lobatto_dlpack(n, method)
            return np.from_dlpack(x_buf), np.from_dlpack(w_buf)
        # NumPy < 2.3, including 1.20-1.21 which has no np.from_dlpack.
        x_ba, w_ba = _core.lobatto_buf(n, method)
        return np.frombuffer(x_ba, dtype=np.float64), np.frombuffer(
            w_ba, dtype=np.float64
        )

    x_buf, w_buf = _core.lobatto_dlpack(n, method)
    return _import_dlpack_buf(x_buf, xp, device=device), _import_dlpack_buf(
        w_buf, xp, device=device
    )


# Back-compat alias
rule = gauss_jacobi

__all__ = [
    "DLPackBuffer",
    "JacobiRule",
    "gauss_jacobi",
    "gauss_jacobi_ends",
    "gauss_lobatto",
    "gauss_radau",
    "gauss_jacobi_dlpack",
    "gauss_jacobi_into",
    "gauss_jacobi_scale",
    "gauss_jacobi_scale_dlpack",
    "rule",
    "GaussJacobiError",
    "status_string",
    "GJP_OK",
    "GJP_ERR_NPTS",
    "GJP_ERR_ALPHA",
    "GJP_ERR_BETA",
    "GJP_ERR_METHOD",
    "GJP_ERR_BOGAERT_AB",
    "GJP_ERR_BOGAERT_N",
    "GJP_ERR_BOUNDS",
    "GJP_ERR_ENDS",
    "__version__",
]
