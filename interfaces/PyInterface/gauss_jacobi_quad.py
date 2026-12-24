# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""High-level Python bindings for GaussJacobiQuad (ctypes → C ABI).

Loads libgjp_cinterp (meson build product). Set GJP_CINTERP to the shared library
path if not found automatically.

Example::

    from gauss_jacobi_quad import gauss_jacobi
    x, w = gauss_jacobi(32, 0.0, 0.0)           # auto
    x, w = gauss_jacobi(40, 0.5, 0.5, method="glr")
    x, w = gauss_lobatto(16)                    # both ends are nodes
    rule = gauss_jacobi_ends(16, 0.5, 0.0, "left")
    rule.log_weights, rule.one_plus_x, rule.barycentric_weights
"""

from __future__ import annotations

__version__ = "0.6.1"


import ctypes
import os
from pathlib import Path
from typing import NamedTuple, Optional, Tuple

import numpy as np

# Status codes (match GaussJacobiQuadCInterp.h)
GJP_OK = 0
GJP_ERR_NPTS = 1
GJP_ERR_ALPHA = 2
GJP_ERR_BETA = 3
GJP_ERR_METHOD = 4
GJP_ERR_BOGAERT_AB = 5
GJP_ERR_BOGAERT_N = 6
GJP_ERR_BOUNDS = 7
GJP_ERR_ENDS = 8

# Values of enum gjp_ends in GaussJacobiQuadCInterp.h.
_ENDS = {"none": 0, "left": 1, "right": 2, "both": 3}

_STATUS_MSG = {
    GJP_OK: "ok",
    GJP_ERR_NPTS: "npts must be positive",
    GJP_ERR_ALPHA: "alpha must be greater than -1",
    GJP_ERR_BETA: "beta must be greater than -1",
    GJP_ERR_METHOD: (
        "unknown method (use auto|rec|gw|algo665|algo665_dc|sturm|glr|gst|bogaert)"
    ),
    GJP_ERR_BOGAERT_AB: "bogaert requires alpha=beta=0 (Gauss-Legendre only)",
    GJP_ERR_BOGAERT_N: "not used: bogaert takes every npts",
    GJP_ERR_BOUNDS: "invalid interval or non-finite scaled node or weight",
    GJP_ERR_ENDS: "ends must be none, left, right or both",
}


class GaussJacobiError(RuntimeError):
    """Raised when a function of the C interface returns a non-zero status."""

    def __init__(self, status: int, method: Optional[str] = None):
        self.status = status
        msg = _STATUS_MSG.get(status, f"unknown status {status}")
        if method is not None:
            msg = f"{msg} (method={method!r})"
        super().__init__(msg)


def _candidate_libs():
    env = os.environ.get("GJP_CINTERP")
    if env:
        yield Path(env)
    here = Path(__file__).resolve().parent
    root = here.parent.parent
    names = [
        "libgjp_cinterp.so",
        "libgjp_cinterp.dylib",
        "gjp_cinterp.dll",
    ]
    search = [
        root / "bbdir",
        root / "build" / "bbdir",
        Path.cwd() / "bbdir",
        Path.cwd(),
        here,
        root,
    ]
    # meson often nests
    for base in list(search):
        if base.is_dir():
            for p in base.rglob("libgjp_cinterp.so"):
                yield p
    for base in search:
        for name in names:
            yield base / name


def _load_lib() -> ctypes.CDLL:
    last = None
    for path in _candidate_libs():
        if path is None or not path.is_file():
            continue
        try:
            return ctypes.CDLL(str(path))
        except OSError as e:
            last = e
    raise FileNotFoundError(
        "Could not load libgjp_cinterp. Build with meson and set GJP_CINTERP "
        f"to the .so path. Last error: {last}"
    )


_lib = None


def _lib_api() -> ctypes.CDLL:
    global _lib
    if _lib is None:
        _lib = _load_lib()
        _lib.gauss_jacobi_rule_c.argtypes = [
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_char_p,
        ]
        _lib.gauss_jacobi_rule_c.restype = ctypes.c_int
        _lib.gauss_jacobi_scale_c.argtypes = [
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        _lib.gauss_jacobi_scale_c.restype = ctypes.c_int
        _lib.gauss_lobatto_rule_c.argtypes = [
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_char_p,
        ]
        _lib.gauss_lobatto_rule_c.restype = ctypes.c_int
        _lib.gauss_jacobi_ends_c.argtypes = [
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
        ] + 6 * [ctypes.POINTER(ctypes.c_double)]
        _lib.gauss_jacobi_ends_c.restype = ctypes.c_int
        _lib.gjp_status_string.argtypes = [ctypes.c_int]
        _lib.gjp_status_string.restype = ctypes.c_char_p
    return _lib


def _ptr(arr: Optional[np.ndarray]):
    """Pointer to the data of arr. None is a null pointer."""
    return None if arr is None else arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _length(npts: int) -> int:
    """npts as a C int. ctypes would wrap a value that does not fit."""
    n = int(npts)
    if n < 1 or n > 2**31 - 1:
        raise GaussJacobiError(GJP_ERR_NPTS)
    return n


def gauss_jacobi(
    npts: int,
    alpha: float,
    beta: float,
    method: Optional[str] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute Gauss–Jacobi nodes and weights.

    Parameters
    ----------
    npts, alpha, beta
        Rule size and Jacobi parameters (alpha, beta > -1).
    method
        None / "auto" for select_method_auto; or gst, rec, gw, algo665,
        algo665_dc, sturm, glr, bogaert (Legendre only).

    Returns
    -------
    nodes, weights : ndarray shape (npts,)

    Raises
    ------
    GaussJacobiError
        On invalid inputs or bogaert policy (does not abort the process).
    """
    n = _length(npts)
    x = np.empty(n, dtype=np.float64)
    w = np.empty(n, dtype=np.float64)
    m = None if method is None else str(method).encode("ascii")
    if m == b"auto":
        m = b""  # empty → Fortran auto policy
    lib = _lib_api()
    st = lib.gauss_jacobi_rule_c(
        n,
        float(alpha),
        float(beta),
        _ptr(x),
        _ptr(w),
        m if m is not None else b"",
    )
    if st != GJP_OK:
        raise GaussJacobiError(st, method)
    return x, w


def gauss_jacobi_scale(nodes, weights, alpha: float, beta: float, a: float, b: float):
    """Map nodes and weights from [-1, 1] to [a, b].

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
    """
    x = np.array(nodes, dtype=np.float64, copy=True)
    w = np.array(weights, dtype=np.float64, copy=True)
    if x.ndim != 1 or x.shape != w.shape:
        raise ValueError("nodes and weights must be 1-d and the same length")
    n = _length(x.size)
    lib = _lib_api()
    st = lib.gauss_jacobi_scale_c(
        n,
        float(alpha),
        float(beta),
        float(a),
        float(b),
        _ptr(x),
        _ptr(w),
    )
    if st != GJP_OK:
        raise GaussJacobiError(st)
    return x, w


class JacobiRule(NamedTuple):
    """Rule for the weight (1-x)^alpha (1+x)^beta, from ``gauss_jacobi_ends``."""

    nodes: np.ndarray
    weights: Optional[np.ndarray]
    one_minus_x: np.ndarray
    one_plus_x: np.ndarray
    log_weights: np.ndarray
    barycentric_weights: np.ndarray


def gauss_jacobi_ends(
    npts: int, alpha: float, beta: float, ends: str = "none", *, weights: bool = True
) -> JacobiRule:
    """Compute a Gauss, Radau or Lobatto rule for a Jacobi weight.

    ``ends`` names the ends of [-1, 1] that are nodes: "none" (Gauss), "left" or
    "right" (Radau), or "both" (Lobatto). ``one_minus_x`` and ``one_plus_x`` keep
    full relative accuracy where the node rounds to an end. ``log_weights`` is
    finite where a weight overflows or underflows. The barycentric weights
    alternate in sign, the last is positive, and the largest magnitude is 1.

    A rule with a weight above the float64 range raises ``GaussJacobiError``
    unless ``weights=False``, which leaves that item None.
    """
    n = _length(npts)
    out = [np.empty(n, dtype=np.float64) for _ in JacobiRule._fields]
    if not weights:
        out[JacobiRule._fields.index("weights")] = None
    st = _lib_api().gauss_jacobi_ends_c(
        n, float(alpha), float(beta), _ENDS.get(ends, -1), *map(_ptr, out)
    )
    if st != GJP_OK:
        raise GaussJacobiError(st)
    return JacobiRule(*out)


def gauss_radau(
    npts: int, alpha: float = 0.0, beta: float = 0.0, *, end: str = "left"
) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss-Radau nodes and weights with a node at -1 ("left") or 1 ("right")."""
    if end not in ("left", "right"):
        raise ValueError(f"end must be 'left' or 'right', not {end!r}")
    return gauss_jacobi_ends(npts, alpha, beta, end)[:2]


def gauss_lobatto(
    npts: int,
    alpha: float = 0.0,
    beta: float = 0.0,
    *,
    method: Optional[str] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss-Lobatto nodes and weights, both ends of [-1, 1] included.

    ``method`` names the method for the interior nodes when alpha = beta = 0.
    """
    if float(alpha) != 0.0 or float(beta) != 0.0:
        if method not in (None, "", "auto", "gst"):
            raise ValueError(
                f"method {method!r} is available for alpha = beta = 0 only; "
                "omit it for other exponents"
            )
        return gauss_jacobi_ends(npts, alpha, beta, "both")[:2]
    n = _length(npts)
    x = np.empty(n, dtype=np.float64)
    w = np.empty(n, dtype=np.float64)
    st = _lib_api().gauss_lobatto_rule_c(
        n, _ptr(x), _ptr(w), (method or "").encode("ascii")
    )
    if st != GJP_OK:
        raise GaussJacobiError(st, method)
    return x, w


# Back-compat alias
rule = gauss_jacobi
