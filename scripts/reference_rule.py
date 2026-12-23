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
"""Gauss-Jacobi, Gauss-Radau and Gauss-Lobatto references to 60 digits.

The rule is computed in MPFR arithmetic (gmpy2), without the library and
without any binary64 formula it uses:

1. Start values are the binary64 eigenvalues of the Jacobi matrix. A node
   closer than ``END_NEWTON`` to an end starts from that end instead, by Newton
   steps that cannot overshoot (all zeros are real).
2. The monic polynomial and its derivative come from the three-term recurrence
   at the start value. The Taylor series there, whose coefficients follow from
   the Jacobi differential equation, gives the zero and the derivative at the
   zero.
3. The weight is ``M_n / ((1 - x^2) P_n'(x)^2)``.

Every rule is checked before it is returned:

- ``n |P/P'|`` is below ``2**-200`` times the distance to the nearest end, and
  the nodes are further apart than that. A polynomial of degree ``n`` with real
  zeros has one within ``n |P/P'|``, so the ``n`` intervals hold one zero each.
- The derivative changes sign from node to node.
- The weights sum to the zeroth moment, and the first and second moments agree
  with their closed forms, to 60 digits.

Radau and Lobatto rules have their interior nodes at the zeros for the weight
function multiplied by ``1 + x``, ``1 - x`` or both. Their end weights are not
taken from the closed form with gamma functions, which the library uses. The
weight of the fixed node of a Radau rule with ``N`` nodes is the reciprocal of
the sum of the squares of the first ``N`` orthonormal polynomials there, and a
Lobatto rule is a Radau rule for the weight times ``1 + x`` or ``1 - x``.

Values are kept as unevaluated sums of two binary64 numbers (32 digits), and
weights as such a sum with a separate exponent, so that a weight below the
binary64 range is still a reference.
"""
from __future__ import annotations

import argparse
import multiprocessing
import os
from dataclasses import dataclass, fields
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import gmpy2
import numpy as np
from gmpy2 import mpfr
from scipy.linalg import eigvalsh_tridiagonal

BITS = 320
# Nodes nearer than this to an end are started from the end.
END_NEWTON = 1e-10
# Relative size at which a Taylor or Newton correction is negligible.
TINY_EXP = -250
CHECK_TOL = 1e-60

ENDS = ("none", "left", "right", "both")


@dataclass
class Reference:
    """One rule. ``*_hi + *_lo`` is the value to about 32 digits.

    ``w = (w_hi + w_lo) * 2**w_exp`` with ``0.5 <= w_hi <= 1``.
    """

    x_hi: np.ndarray
    x_lo: np.ndarray
    omx_hi: np.ndarray
    omx_lo: np.ndarray
    opx_hi: np.ndarray
    opx_lo: np.ndarray
    w_hi: np.ndarray
    w_lo: np.ndarray
    w_exp: np.ndarray
    logw_hi: np.ndarray
    logw_lo: np.ndarray
    # Relative residuals of the zeroth, first and second moments.
    moments: np.ndarray


def _split(value: mpfr) -> Tuple[float, float]:
    high = float(value)
    return high, float(value - high)


@dataclass
class _Problem:
    """Monic recurrence and derived constants of one ``(n, a, b)``."""

    n: int
    a: mpfr
    b: mpfr
    diag: List[mpfr]
    off: List[mpfr]
    deriv_shift: mpfr
    deriv_scale: mpfr


def _problem(n: int, a: mpfr, b: mpfr) -> _Problem:
    ab = a + b
    diag = [(b - a) / (ab + 2)]
    off = [mpfr(0)]
    diff = (b - a) * ab
    for k in range(1, n):
        s = 2 * k + ab
        diag.append(diff / (s * (s + 2)))
        if k == 1:
            off.append(4 * (1 + a) * (1 + b) / (s * s * (s + 1)))
        else:
            off.append(
                4 * k * (k + a) * (k + b) * (k + ab) / (s * s * (s + 1) * (s - 1))
            )
    s = 2 * n + ab
    # k_{n-1}/k_n of the standard normalisation.
    if n == 1:
        lead = 2 / (ab + 2)
    else:
        lead = 2 * n * (n + ab) / (s * (s - 1))
    return _Problem(
        n=n,
        a=a,
        b=b,
        diag=diag,
        off=off,
        deriv_shift=(a - b) / s,
        deriv_scale=2 * (n + a) * (n + b) / s * lead,
    )


def _evaluate(prob: _Problem, x: mpfr, qp: mpfr) -> Tuple[mpfr, mpfr]:
    """Monic polynomial and derivative at ``x``; ``qp`` is ``(1-x)(1+x)``."""
    fmms = gmpy2.fmms
    prev = mpfr(1)
    cur = x - prob.diag[0]
    if prob.a == prob.b:
        for bk in prob.off[1:]:
            prev, cur = cur, fmms(x, cur, bk, prev)
    else:
        for ak, bk in zip(prob.diag[1:], prob.off[1:]):
            prev, cur = cur, fmms(x - ak, cur, bk, prev)
    deriv = (prob.n * (prob.deriv_shift - x) * cur + prob.deriv_scale * prev) / qp
    return cur, deriv


def _taylor_zero(
    prob: _Problem, x: mpfr, qp: mpfr, value: mpfr, deriv: mpfr
) -> Tuple[mpfr, mpfr]:
    """Offset of the zero near ``x`` and the derivative there."""
    ab = prob.a + prob.b
    amb = prob.a - prob.b
    n = prob.n
    coef = [value, deriv]
    step = -value / deriv
    if step == 0:
        return mpfr(0), deriv
    # Terms until the last one is negligible against the first derivative term.
    bound = abs(deriv) * gmpy2.exp2(TINY_EXP)
    power = mpfr(1)
    size = 4 * abs(step)
    k = 0
    while True:
        nxt = (
            (k + 1) * ((2 * k + ab + 2) * x + amb) * coef[k + 1]
            + (k - n) * (k + n + ab + 1) * coef[k]
        ) / (qp * ((k + 2) * (k + 1)))
        coef.append(nxt)
        power *= size
        k += 1
        if k >= n - 1:
            break
        if k > 4 and abs(nxt) * power * k < bound:
            break
        if k > 400:
            raise ArithmeticError("Taylor series does not converge")
    for _ in range(60):
        poly = mpfr(0)
        slope = mpfr(0)
        for c in reversed(coef):
            slope = slope * step + poly
            poly = poly * step + c
        delta = poly / slope
        step -= delta
        if abs(delta) <= abs(step) * gmpy2.exp2(TINY_EXP // 2):
            break
    else:
        raise ArithmeticError("Newton on the Taylor polynomial does not converge")
    poly = mpfr(0)
    slope = mpfr(0)
    for c in reversed(coef):
        slope = slope * step + poly
        poly = poly * step + c
    return step - poly / slope, slope


_ACTIVE: Optional[_Problem] = None


def _solve_node(task: Tuple[float, int]) -> Tuple[bytes, bytes, bytes, bytes]:
    """``(1-x, 1+x, P', n P/P')`` for one start value.

    ``side`` is 0 for an interior start, and +1 or -1 for the outermost node at
    that end when the start value is too close to it.
    """
    start, side = task
    prob = _ACTIVE
    assert prob is not None
    gmpy2.get_context().precision = BITS
    if side == 0:
        x = mpfr(start)
        omx = 1 - x
        opx = 1 + x
    else:
        dist = mpfr(0)
        for _ in range(200):
            x = side * (1 - dist)
            near = dist
            far = 2 - dist
            if dist == 0:
                # P'(1)/P(1) = n (n+a+b+1) / (2 (a+1)).
                edge = prob.a if side > 0 else prob.b
                step = 2 * (edge + 1) / (prob.n * (prob.n + prob.a + prob.b + 1))
            else:
                value, deriv = _evaluate(prob, x, near * far)
                step = value / deriv * side
            dist += step
            if abs(step) < dist * mpfr("1e-20"):
                break
        else:
            raise ArithmeticError("end Newton does not converge")
        omx = dist if side > 0 else 2 - dist
        opx = 2 - dist if side > 0 else dist
        x = side * (1 - dist)
    value, deriv = _evaluate(prob, x, omx * opx)
    step, slope = _taylor_zero(prob, x, omx * opx, value, deriv)
    omx -= step
    opx += step
    return tuple(gmpy2.to_binary(v) for v in (omx, opx, slope, step))


def _residual(task: Tuple[bytes, bytes]) -> bytes:
    """``n |P/P'|`` over the distance to the nearest end, from the recurrence."""
    gmpy2.get_context().precision = BITS
    prob = _ACTIVE
    assert prob is not None
    omx, opx = (gmpy2.from_binary(v) for v in task)
    x = 1 - omx if omx < 1 else opx - 1
    value, deriv = _evaluate(prob, x, omx * opx)
    return gmpy2.to_binary(prob.n * abs(value / deriv) / min(omx, opx))


def _map(func, tasks: Sequence, processes: int, chunk: int):
    if processes <= 1 or len(tasks) < 4 * processes:
        return [func(t) for t in tasks]
    ctx = multiprocessing.get_context("fork")
    with ctx.Pool(processes) as pool:
        return pool.map(func, tasks, chunksize=chunk)


def _interior(
    n: int, a: mpfr, b: mpfr, processes: int
) -> Tuple[List[mpfr], List[mpfr], List[mpfr]]:
    """``1-x``, ``1+x`` and weights of the ``n``-point rule, ascending in x."""
    global _ACTIVE
    prob = _problem(n, a, b)
    _ACTIVE = prob
    if n == 1:
        start = np.array([float(prob.diag[0])])
    else:
        d = np.array([float(v) for v in prob.diag])
        e = np.array([float(gmpy2.sqrt(v)) for v in prob.off[1:]])
        start = np.sort(eigvalsh_tridiagonal(d, e))
    symmetric = a == b
    tasks = []
    half = (n + 1) // 2 if symmetric else 0
    for i, s in enumerate(start):
        if i < n - half and symmetric:
            continue
        side = 0
        if i == n - 1 and 1.0 - s < END_NEWTON:
            side = 1
        elif i == 0 and 1.0 + s < END_NEWTON:
            side = -1
        tasks.append((float(s), side))
    if symmetric and n % 2:
        tasks[0] = (0.0, 0)
    chunk = max(1, len(tasks) // (16 * max(1, processes)))
    raw = _map(_solve_node, tasks, processes, chunk)
    rows = [tuple(gmpy2.from_binary(v) for v in item) for item in raw]
    omx = [r[0] for r in rows]
    opx = [r[1] for r in rows]
    slope = [r[2] for r in rows]
    # Certificate: disjoint intervals of radius n |P/P'|, alternating slopes.
    stride = max(1, len(rows) // 64)
    picks = sorted(set(range(0, len(rows), stride)) | {0, len(rows) - 1})
    checks = _map(
        _residual,
        [(gmpy2.to_binary(omx[i]), gmpy2.to_binary(opx[i])) for i in picks],
        processes,
        4,
    )
    worst = max(gmpy2.from_binary(v) for v in checks)
    if worst > gmpy2.exp2(-200):
        raise ArithmeticError(f"residual {float(worst):.3e} at n={n}")
    if symmetric:
        flip = 1 if n % 2 else 0
        sign = -1 if (n - 1) % 2 else 1
        left = list(range(len(rows) - 1, flip - 1, -1))
        omx, opx = (
            [opx[i] for i in left] + omx,
            [omx[i] for i in left] + opx,
        )
        slope = [sign * slope[i] for i in left] + slope
    if len(omx) != n:
        raise ArithmeticError(f"{len(omx)} nodes instead of {n}")
    for i in range(1, n):
        if not opx[i] - opx[i - 1] > gmpy2.exp2(-150) * min(opx[i], omx[i]):
            raise ArithmeticError(f"nodes {i - 1} and {i} are not separated")
        if gmpy2.sign(slope[i]) * gmpy2.sign(slope[i - 1]) >= 0:
            raise ArithmeticError(f"derivative signs at {i - 1} and {i}")
    ab = a + b
    # log of M_n / k_n^2 with the monic normalisation.
    lg = gmpy2.lgamma
    ln2 = gmpy2.const_log2()
    log_scale = (
        (ab + 1) * ln2
        + lg(n + a + 1)[0]
        + lg(n + b + 1)[0]
        - lg(mpfr(n + 1))[0]
        - lg(n + ab + 1)[0]
        - 2 * (lg(2 * n + ab + 1)[0] - lg(mpfr(n + 1))[0] - lg(n + ab + 1)[0] - n * ln2)
    )
    scale = gmpy2.exp(log_scale)
    wts = [scale / (q * p * s * s) for q, p, s in zip(omx, opx, slope)]
    return omx, opx, wts


def _moments(a: mpfr, b: mpfr) -> Tuple[mpfr, mpfr, mpfr]:
    """Zeroth, first and second moments of the weight function."""
    ab = a + b
    lg = gmpy2.lgamma
    mu0 = gmpy2.exp(
        (ab + 1) * gmpy2.const_log2() + lg(a + 1)[0] + lg(b + 1)[0] - lg(ab + 2)[0]
    )
    mean = (b - a) / (ab + 2)
    var = 4 * (a + 1) * (b + 1) / ((ab + 2) ** 2 * (ab + 3))
    return mu0, mu0 * mean, mu0 * (var + mean * mean)


def _fixed_weight(npts: int, a: mpfr, b: mpfr) -> mpfr:
    """Weight of the node +1 in the Radau rule with ``npts`` nodes."""
    prob = _problem(npts, a, b)
    norm = _moments(a, b)[0]
    before, here = mpfr(0), mpfr(1)
    total = 1 / norm
    for k in range(1, npts):
        before, here = here, (1 - prob.diag[k - 1]) * here - prob.off[k - 1] * before
        norm *= prob.off[k]
        total += here * here / norm
    return 1 / total


def compute_reference(
    npts: int, alpha: float, beta: float, ends: str = "none", processes: int = 1
) -> Reference:
    """The ``npts``-point rule; ``npts`` counts the fixed end nodes."""
    if ends not in ENDS:
        raise ValueError(f"ends must be one of {ENDS}")
    ctx = gmpy2.get_context()
    saved = ctx.precision
    ctx.precision = BITS
    try:
        a = mpfr(alpha)
        b = mpfr(beta)
        left = ends in ("left", "both")
        right = ends in ("right", "both")
        inner = npts - int(left) - int(right)
        if inner < 0 or npts < 1:
            raise ValueError("too few points")
        omx: List[mpfr] = []
        opx: List[mpfr] = []
        wts: List[mpfr] = []
        if inner > 0:
            omx, opx, wts = _interior(inner, a + int(right), b + int(left), processes)
        if right:
            wts = [w / q for w, q in zip(wts, omx)]
        if left:
            wts = [w / p for w, p in zip(wts, opx)]
        mu = _moments(a, b)
        if left and right:
            minus = _fixed_weight(npts - 1, b, a + 1) / 2
            plus = _fixed_weight(npts - 1, a, b + 1) / 2
        elif left:
            minus = _fixed_weight(npts, b, a)
        elif right:
            plus = _fixed_weight(npts, a, b)
        if right:
            omx, opx, wts = omx + [mpfr(0)], opx + [mpfr(2)], wts + [plus]
        if left:
            omx, opx, wts = [mpfr(2)] + omx, [mpfr(0)] + opx, [minus] + wts
        if len(wts) != npts or min(wts) <= 0:
            raise ArithmeticError("weights are not positive")
        xs = [1 - q if q < p else p - 1 for q, p in zip(omx, opx)]
        degree = 2 * npts - 1 - int(left) - int(right)
        residual = []
        for power, moment in enumerate(mu):
            if degree < power:
                residual.append(0.0)
                continue
            total = sum((w * x**power for w, x in zip(wts, xs)), mpfr(0))
            residual.append(float(abs(total - moment) / mu[0]))
        if max(residual) > CHECK_TOL:
            raise ArithmeticError(f"moments {residual} at n={npts}")
        rows = {f.name: [] for f in fields(Reference)}
        for q, p, x, w in zip(omx, opx, xs, wts):
            for name, value in (("x", x), ("omx", q), ("opx", p)):
                high, low = _split(value)
                rows[f"{name}_hi"].append(high)
                rows[f"{name}_lo"].append(low)
            expo = gmpy2.get_exp(w)
            high, low = _split(w / gmpy2.exp2(expo))
            rows["w_hi"].append(high)
            rows["w_lo"].append(low)
            rows["w_exp"].append(int(expo))
            high, low = _split(gmpy2.log(w))
            rows["logw_hi"].append(high)
            rows["logw_lo"].append(low)
        rows["moments"] = residual
        data = {
            k: np.asarray(v, dtype=np.int64 if k == "w_exp" else np.float64)
            for k, v in rows.items()
        }
        return Reference(**data)
    finally:
        ctx.precision = saved


def cache_name(npts: int, alpha: float, beta: float, ends: str) -> str:
    """File name that keeps the exact binary64 parameters."""
    a = float(alpha).hex().replace("0x", "").replace("+", "")
    b = float(beta).hex().replace("0x", "").replace("+", "")
    return f"n{npts}_a{a}_b{b}_{ends}.npz"


def load_reference(
    npts: int,
    alpha: float,
    beta: float,
    ends: str = "none",
    cache: Optional[Path] = None,
    processes: int = 1,
) -> Reference:
    """``compute_reference`` with an optional directory of stored rules."""
    if cache is None:
        return compute_reference(npts, alpha, beta, ends, processes)
    path = Path(cache) / cache_name(npts, alpha, beta, ends)
    if path.exists():
        with np.load(path) as stored:
            return Reference(**{f.name: stored[f.name] for f in fields(Reference)})
    ref = compute_reference(npts, alpha, beta, ends, processes)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.npz")
    np.savez(tmp, **{f.name: getattr(ref, f.name) for f in fields(Reference)})
    os.replace(tmp, path)
    return ref


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("npts", type=int)
    parser.add_argument("alpha", type=float)
    parser.add_argument("beta", type=float)
    parser.add_argument("--ends", choices=ENDS, default="none")
    parser.add_argument("--processes", type=int, default=1)
    args = parser.parse_args(argv)
    ref = compute_reference(args.npts, args.alpha, args.beta, args.ends, args.processes)
    ctx = gmpy2.get_context()
    ctx.precision = 120
    for i in range(len(ref.x_hi)):
        x = mpfr(float(ref.x_hi[i])) + mpfr(float(ref.x_lo[i]))
        w = (mpfr(float(ref.w_hi[i])) + mpfr(float(ref.w_lo[i]))) * gmpy2.exp2(
            int(ref.w_exp[i])
        )
        print(f"{x:.31e} {w:.31e}")
    print("# moment residuals", *(f"{v:.1e}" for v in ref.moments))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
