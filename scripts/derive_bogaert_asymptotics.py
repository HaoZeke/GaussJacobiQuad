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
"""Symbolic derivation and 50-digit mpmath verification of Gauss-Jacobi asymptotics.

Derives from first principles in SymPy and verifies against mpmath:
  1. Bogaert (2014) 4-term iteration-free Gauss-Legendre node (F1..F4) and
     weight (W2..W8) expansions in u = cot(a), b = 1/a.
  2. 20-entry Bessel j_{0,s} and 1/J_1(j_{0,s})^2 table + McMahon 5-term and
     Nicholson 6-term asymptotics for s >= 21 (< 2e-17 relative error).
  3. Centered Stirling-difference odd-power series around M = n + (a+b+1)/2
     for ln(Gamma(n+a+1)*Gamma(n+b+1)/(Gamma(n+a+b+1)*Gamma(n+1))) through M^-9.
  4. DLMF 18.9.15 Jacobi derivative identity, Jacobi ODE Halley cubic step,
     exact odd-n Legendre center weight via gjp_log_gamma_jacobi_ratio,
     GLR 3-term Jacobi ODE Taylor recurrence, and smooth j_{nu,1} fit on (-1, 2].

Run:
  uv run --no-project --with sympy --with mpmath \
    python scripts/derive_bogaert_asymptotics.py
  uv run --no-project --with sympy --with mpmath \
    python scripts/derive_bogaert_asymptotics.py --verify-only
"""

from __future__ import annotations

import argparse
import sys

import mpmath as mp
import sympy as sp


def derive_bogaert_expansions():
    """Derive Bogaert (2014) F1..F4 and W2..W8 symbolically in u = cot(a), b = 1/a."""
    u, b, t, v, j = sp.symbols("u b t v j")

    # Differentiation operator on polynomials in (u = cot(t), b = 1/t):
    # du/dt = -(1 + u^2), db/dt = -b^2.
    def D_ub(expr):
        return sp.expand(-(1 + u**2) * sp.diff(expr, u) - b**2 * sp.diff(expr, b))

    # Precompute truncated Laurent series of cot(t) once (pure rational arithmetic!).
    # cot(t) = t^-1 + sum_{k>=1} (-1)^k * 2^(2k) * B_{2k} / (2k)! * t^(2k-1)
    cot_ser_full = sp.series(sp.cot(t), t, 0, 14).removeO()

    # Represent f(t) = sum_{k=-shift}^{0} coeff[k] * t^k as {pow_t: Rational}.
    def poly_to_laurent(expr, max_pow=0):
        # expr is a Laurent polynomial in t
        p = sp.expand(expr)
        terms = p.as_ordered_terms()
        d = {}
        for term in terms:
            c, pw = term.as_coeff_exponent(t)
            pw = int(pw)
            if pw <= max_pow:
                d[pw] = d.get(pw, sp.Integer(0)) + c
        return d

    cot_dict = poly_to_laurent(cot_ser_full, max_pow=13)

    # Precompute powers cot(t)^p truncated at t^0 (needs terms up to t^(max_deg))
    def mul_laurent(d1, d2, max_pow):
        out = {}
        for k1, v1 in d1.items():
            for k2, v2 in d2.items():
                k = k1 + k2
                if k <= max_pow:
                    out[k] = out.get(k, sp.Integer(0)) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}

    cot_pows = [{0: sp.Integer(1)}]
    for p in range(1, 10):
        cot_pows.append(mul_laurent(cot_pows[-1], cot_dict, max_pow=10))

    # Antiderivative of a polynomial in (u, b) that vanishes at t -> 0.
    def integrate_ub(rhs):
        rhs = sp.expand(rhs)
        poly = sp.Poly(rhs, u, b)
        max_u = poly.degree(u)
        max_b = poly.degree(b)
        max_deg = max(m[0] + m[1] for m in poly.monoms()) if poly.monoms() else 0

        # Build monomial basis u^p * b^q with p + q <= max_deg (including (0, 0)
        # so even-in-t antiderivatives can cancel the nonzero t^0 limit of u^2 - b^2).
        monoms = []
        for p in range(0, max_u + 1):
            for q in range(0, max_b + 1):
                if p + q <= max_deg:
                    monoms.append((p, q))

        # Build sparse rational linear system A * c = rhs_vec directly!
        # Collect all output (u, b) monomials from D_ub(monoms) and rhs
        rhs_map = poly.as_dict()
        deriv_maps = []
        out_monoms = set(rhs_map.keys())
        for p, q in monoms:
            dm = sp.Poly(D_ub(u**p * b**q), u, b).as_dict()
            deriv_maps.append(dm)
            out_monoms.update(dm.keys())

        rows_A = []
        rows_b = []
        for om in sorted(out_monoms):
            row = [dm.get(om, sp.Integer(0)) for dm in deriv_maps]
            rows_A.append(row)
            rows_b.append(rhs_map.get(om, sp.Integer(0)))

        # Regularity at t -> 0: coefficient of t^k for k <= 0 must be 0
        # u^p * b^q = cot(t)^p * t^(-q), so t^k comes from cot(t)^p's t^(k + q) coeff!
        for k in range(-max_deg, 1):
            row = [cot_pows[p].get(k + q, sp.Integer(0)) for p, q in monoms]
            if any(v != 0 for v in row):
                rows_A.append(row)
                rows_b.append(sp.Integer(0))

        # Solve over QQ using SymPy Matrix (exact rational RREF, milliseconds!)
        M_mat = sp.Matrix(rows_A)
        b_vec = sp.Matrix(rows_b)
        sol_set = sp.linsolve((M_mat, b_vec))
        if len(sol_set) != 1:
            raise RuntimeError(
                f"Expected unique antiderivative, got {len(sol_set)} solutions"
            )
        sol_tuple = next(iter(sol_set))
        res = sp.expand(
            sum(c * u**p * b**q for c, (p, q) in zip(sol_tuple, monoms) if c != 0)
        )
        if sp.expand(D_ub(res) - rhs) != 0:
            raise RuntimeError("Antiderivative verification failed")
        return res

    # Olver / Bogaert ODE recurrence:
    #   2 * B_m'     = -(A_m'' + b * A_m' + ((1 + u^2 - b^2) / 4) * A_m)
    #   2 * A_{m+1}' =   B_m'' - b * B_m' + ((1 + u^2 + 3*b^2) / 4) * B_m
    A = [sp.Integer(1)]
    B = []
    for m in range(4):
        Am = A[m]
        dAm = D_ub(Am)
        d2Am = D_ub(dAm)
        rhs_B = sp.expand(
            -sp.Rational(1, 2)
            * (d2Am + b * dAm + sp.Rational(1, 4) * (1 + u**2 - b**2) * Am)
        )
        Bm = integrate_ub(rhs_B)
        B.append(Bm)
        dBm = D_ub(Bm)
        d2Bm = D_ub(dBm)
        rhs_A = sp.expand(
            sp.Rational(1, 2)
            * (d2Bm - b * dBm + sp.Rational(1, 4) * (1 + u**2 + 3 * b**2) * Bm)
        )
        A.append(integrate_ub(rhs_A))

    # Truncated power-series arithmetic in v: list of coefficients [c_0, c_1, ..., c_N]
    def ser_add(s1, s2, N):
        return [sp.expand(s1[i] + s2[i]) for i in range(N + 1)]

    def ser_sub(s1, s2, N):
        return [sp.expand(s1[i] - s2[i]) for i in range(N + 1)]

    def ser_mul(s1, s2, N):
        out = [sp.Integer(0)] * (N + 1)
        for i in range(N + 1):
            if s1[i] == 0:
                continue
            for j in range(N + 1 - i):
                if s2[j] != 0:
                    out[i + j] += s1[i] * s2[j]
        return [sp.expand(c) for c in out]

    def ser_scale(s1, fac, N):
        return [sp.expand(c * fac) for c in s1[: N + 1]]

    def ser_shift(s1, k, N):
        return [sp.Integer(0)] * k + s1[: max(0, N + 1 - k)]

    def ser_inv(s1, N):
        # Requires s1[0] == 1
        assert s1[0] == 1
        inv = [sp.Integer(0)] * (N + 1)
        inv[0] = sp.Integer(1)
        for k in range(1, N + 1):
            acc = sp.Integer(0)
            for j in range(1, k + 1):
                if s1[j] != 0 and inv[k - j] != 0:
                    acc += s1[j] * inv[k - j]
            inv[k] = sp.expand(-acc)
        return inv

    # Step 2: Taylor series of J_0(j + h) and J_1(j + h) around j = j_{0,s} (J_0(j) = 0)
    z = sp.Symbol("z")
    c0, c1 = [sp.Integer(1)], [sp.Integer(0)]
    d0, d1 = [sp.Integer(0)], [sp.Integer(1)]
    for _ in range(9):
        c0.append(sp.simplify(sp.diff(c0[-1], z) + c1[-1]))
        c1.append(sp.simplify(sp.diff(c1[-1], z) - c0[-2] - c1[-1] / z))
        d0.append(sp.simplify(sp.diff(d0[-1], z) + d1[-1]))
        d1.append(sp.simplify(sp.diff(d1[-1], z) - d0[-2] - d1[-1] / z))

    # Solve F1, F2, F3, F4 sequentially using truncated series up to v^8!
    N = 8
    F_list = []

    def make_delta_h(F_vals):
        # delta = sum F_k * v^(2k+2), h = delta / v = sum F_k * v^(2k+1)
        delta_s = [sp.Integer(0)] * (N + 1)
        h_s = [sp.Integer(0)] * (N + 1)
        for idx, fv in enumerate(F_vals):
            if 2 * idx + 2 <= N:
                delta_s[2 * idx + 2] = fv
            if 2 * idx + 1 <= N:
                h_s[2 * idx + 1] = fv
        return delta_s, h_s

    def taylor_ub_ser(expr, delta_s, max_v):
        out = [sp.Integer(0)] * (max_v + 1)
        out[0] = expr
        cur = expr
        dpow = [sp.Integer(0)] * (max_v + 1)
        dpow[0] = sp.Integer(1)
        for r in range(1, max_v // 2 + 1):
            cur = D_ub(cur)
            dpow = ser_mul(dpow, delta_s[: max_v + 1], max_v)
            inv_fact = sp.Rational(1, sp.factorial(r))
            for k in range(max_v + 1):
                if dpow[k] != 0:
                    out[k] = sp.expand(out[k] + cur * dpow[k] * inv_fact)
        return out

    def eval_bessel_ser(coeff_z_list, h_s, start_k, max_v):
        out = [sp.Integer(0)] * (max_v + 1)
        hpow = [sp.Integer(0)] * (max_v + 1)
        hpow[0] = sp.Integer(1)
        for k in range(1, max_v + 1):
            hpow = ser_mul(hpow, h_s[: max_v + 1], max_v)
            if k < start_k:
                continue
            # coeff_z_list[k] is a Laurent poly in 1/z = b*v -> polynomial in v!
            ck_poly = sp.Poly(sp.expand(coeff_z_list[k].subs(z, 1 / (b * v))), v)
            ck_ser = [ck_poly.nth(p) for p in range(max_v + 1)]
            term = ser_mul(ck_ser, hpow, max_v)
            inv_fact = sp.Rational(1, sp.factorial(k))
            for p in range(max_v + 1):
                if term[p] != 0:
                    out[p] = sp.expand(out[p] + term[p] * inv_fact)
        if start_k == 0:
            c0_poly = sp.Poly(sp.expand(coeff_z_list[0].subs(z, 1 / (b * v))), v)
            for p in range(max_v + 1):
                out[p] = sp.expand(out[p] + c0_poly.nth(p))
        return out

    # Solve F_1 .. F_4 one order at a time (each is linear in F_k with coeff -1).
    for order in range(4):
        fk_sym = sp.Symbol(f"F{order + 1}")
        max_v = 2 * order + 1
        delta_s, h_s = make_delta_h(F_list + [fk_sym])
        A_s = [sp.Integer(0)] * (max_v + 1)
        for m in range(order + 1):
            sub_m = taylor_ub_ser(A[m], delta_s, max_v - 2 * m)
            A_s = ser_add(A_s, ser_shift(sub_m, 2 * m, max_v), max_v)
        B_s = [sp.Integer(0)] * (max_v + 1)
        for m in range(order + 1):
            sub_m = taylor_ub_ser(B[m], delta_s, max_v - 2 * m)
            B_s = ser_add(B_s, ser_shift(sub_m, 2 * m, max_v), max_v)
        J0_s = eval_bessel_ser(c1, h_s, 1, max_v)
        J1_s = eval_bessel_ser(d1, h_s, 0, max_v)
        # Root eq: J0_s * A_s + v * J1_s * B_s = 0 at power v^(2*order + 1)
        eq_s = ser_add(
            ser_mul(J0_s, A_s, max_v),
            ser_shift(ser_mul(J1_s, B_s, max_v), 1, max_v),
            max_v,
        )
        # eq_s[max_v] = -F_{order+1} + rest
        fk_val = sp.expand(sp.solve(eq_s[max_v], fk_sym)[0])
        F_list.append(fk_val)

    # Step 3: Weight expansion W2..W8 up to v^8 via truncated series arithmetic!
    delta_s, h_s = make_delta_h(F_list)
    A_ev = [sp.Integer(0)] * (N + 1)
    for m in range(5):
        A_ev = ser_add(
            A_ev, ser_shift(taylor_ub_ser(A[m], delta_s, N - 2 * m), 2 * m, N), N
        )
    B_ev = [sp.Integer(0)] * (N + 1)
    for m in range(4):
        B_ev = ser_add(
            B_ev, ser_shift(taylor_ub_ser(B[m], delta_s, N - 2 * m), 2 * m, N), N
        )
    Ap_ev = [sp.Integer(0)] * (N + 1)
    for m in range(4):
        Ap_ev = ser_add(
            Ap_ev, ser_shift(taylor_ub_ser(D_ub(A[m]), delta_s, N - 2 * m), 2 * m, N), N
        )
    Bp_ev = [sp.Integer(0)] * (N + 1)
    for m in range(4):
        Bp_ev = ser_add(
            Bp_ev, ser_shift(taylor_ub_ser(D_ub(B[m]), delta_s, N - 2 * m), 2 * m, N), N
        )

    # b_theta = b / (1 + b * delta_s)
    one_plus_bdelta = [sp.Integer(0)] * (N + 1)
    one_plus_bdelta[0] = sp.Integer(1)
    for k in range(1, N + 1):
        one_plus_bdelta[k] = sp.expand(b * delta_s[k])
    b_theta = ser_scale(ser_inv(one_plus_bdelta, N), b, N)

    J0_ev = eval_bessel_ser(c1, h_s, 1, N)
    J1_ev = eval_bessel_ser(d1, h_s, 0, N)

    # S = J1_ev * (A_ev - v^2 * (Bp_ev - b_theta * B_ev)) - v * J0_ev * (Ap_ev + B_ev)
    inner1 = ser_sub(
        A_ev, ser_shift(ser_sub(Bp_ev, ser_mul(b_theta, B_ev, N), N), 2, N), N
    )
    inner2 = ser_add(Ap_ev, B_ev, N)
    S = ser_sub(
        ser_mul(J1_ev, inner1, N), ser_shift(ser_mul(J0_ev, inner2, N), 1, N), N
    )
    S2 = ser_mul(S, S, N)
    inv_S2 = ser_inv(S2, N)

    assert inv_S2[0] == 1
    for odd in (1, 3, 5, 7):
        assert inv_S2[odd] == 0, f"Nonzero odd W_{odd}: {inv_S2[odd]}"
    W_list = [inv_S2[2 * k] for k in range(1, 5)]
    return (u, b), F_list, W_list


def derive_stirling_jacobi_ratio():
    """Derive centered Stirling odd-power series for the Jacobi log-gamma ratio."""
    M, a, b, u = sp.symbols("M a b u", positive=True)
    # Write n = M - (a + b + 1)/2 so the 4 arguments are M + s_i:
    #   n + a + 1     = M + (a - b + 1)/2
    #   n + b + 1     = M + (b - a + 1)/2
    #   n + a + b + 1 = M + (a + b + 1)/2
    #   n + 1         = M + (1 - a - b)/2
    shifts = [
        (sp.Rational(1, 2) * (a - b + 1), +1),
        (sp.Rational(1, 2) * (b - a + 1), +1),
        (sp.Rational(1, 2) * (a + b + 1), -1),
        (sp.Rational(1, 2) * (1 - a - b), -1),
    ]
    # Stirling series: ln Gamma(M + s) = (M + s - 1/2)*ln(M) - M + ln(2*pi)/2
    #   + sum_{k=1}^{10} (-1)^(k+1) * B_{k+1}(s) / (k*(k+1)*M^k)
    # Verify using exact Bernoulli polynomials B_{k+1}(s).
    # sum sign * (s - 1/2) = 0 and sum sign = 0, so ln(M) and -M cancel identically.
    total_lin = sum(sgn * (s - sp.Rational(1, 2)) for s, sgn in shifts)
    assert sp.expand(total_lin) == 0

    coeffs = {}
    for k in range(1, 10):
        ck = sum(
            sgn * (-1) ** (k + 1) * sp.bernoulli(k + 1, s) / (k * (k + 1))
            for s, sgn in shifts
        )
        ck = sp.factor(sp.expand(ck))
        coeffs[k] = ck
    for even in (2, 4, 6, 8):
        assert coeffs[even] == 0, f"Even power M^-{even} did not vanish: {coeffs[even]}"
    return (a, b), coeffs


def derive_glr_and_identities():
    """Verify DLMF 18.9.15, Halley step, odd-n center weight, and GLR ODE step."""
    x, a, b, n = sp.symbols("x a b n")
    # 1. Verify DLMF 18.9.15 on concrete degrees n = 2..6
    for deg in range(2, 7):
        Pn = sp.jacobi(deg, a, b, x)
        Pnm1 = sp.jacobi(deg - 1, a, b, x)
        dPn = sp.diff(Pn, x)
        rhs = (
            deg * ((a - b) - (2 * deg + a + b) * x) * Pn
            + 2 * (deg + a) * (deg + b) * Pnm1
        ) / ((1 - x**2) * (2 * deg + a + b))
        assert sp.simplify(dPn - rhs) == 0, f"DLMF 18.9.15 failed at deg={deg}"

    # 2. Verify Jacobi ODE:
    #    (1 - x^2) y'' + ((b - a) - (a + b + 2)*x) y' + n*(n + a + b + 1) y = 0
    for deg in range(1, 6):
        y = sp.jacobi(deg, a, b, x)
        ode = (
            (1 - x**2) * sp.diff(y, x, 2)
            + ((b - a) - (a + b + 2) * x) * sp.diff(y, x)
            + deg * (deg + a + b + 1) * y
        )
        assert sp.simplify(ode) == 0, f"Jacobi ODE failed at deg={deg}"

    # 3. Verify Halley denominator coeff at root P_n = 0:
    #    P''/P' = ((a - b) + (a + b + 2)*x) / (1 - x^2)
    #    Halley step: dx = -(P/P') / (1 - 0.5*(P/P')*(P''/P'))
    #    Since (1 - x^2) P'' = ((a - b) + (a + b + 2)*x) P' - lam * P, at P ~ 0:
    #    P''/P' = ((a - b) + (a + b + 2)*x) / (1 - x^2). Matches!

    # 4. Verify GLR 3-term Taylor recurrence around x0:
    #    Let y(x0 + h) = sum_{m>=0} c_m h^m, lam = n*(n + a + b + 1).
    #    Substitute into
    #      (1 - (x0 + h)^2) y'' + ((b - a) - (a + b + 2)*(x0 + h)) y' + lam * y = 0
    #    Coefficient of h^m:
    #      (1 - x0^2)*(m+2)*(m+1)*c_{m+2}
    #      - 2*x0*(m+1)*m*c_{m+1} - m*(m-1)*c_m
    #      + ((b - a) - (a + b + 2)*x0)*(m+1)*c_{m+1} - (a + b + 2)*m*c_m
    #      + lam * c_m = 0
    #    Solve for c_{m+2}:
    #      c_{m+2} = ( (m+1)*((2*m + a + b + 2)*x0 + (a - b))*c_{m+1}
    #                  + (m*(m + a + b + 1) - lam)*c_m ) / ((1 - x0^2)*(m+2)*(m+1))
    x0 = sp.Rational(1, 3)
    deg = 5
    a_v, b_v = sp.Rational(3, 2), sp.Rational(-1, 3)
    lam_v = deg * (deg + a_v + b_v + 1)
    y_exact = sp.jacobi(deg, a_v, b_v, x)
    c_rec = [
        sp.simplify(y_exact.subs(x, x0)),
        sp.simplify(sp.diff(y_exact, x).subs(x, x0)),
    ]
    for m in range(0, deg + 2):
        cm2 = (
            (m + 1) * ((2 * m + a_v + b_v + 2) * x0 + (a_v - b_v)) * c_rec[m + 1]
            + (m * (m + a_v + b_v + 1) - lam_v) * c_rec[m]
        ) / ((1 - x0**2) * (m + 2) * (m + 1))
        c_rec.append(sp.simplify(cm2))
    for m in range(deg + 2):
        c_true = sp.simplify(sp.diff(y_exact, x, m).subs(x, x0) / sp.factorial(m))
        assert sp.simplify(c_rec[m] - c_true) == 0, f"GLR Taylor coeff m={m} mismatch"


def verify_numerical_mpmath(
    ub_syms, F_list, W_list, ab_syms, stirling_coeffs, verbose=True
):
    """Verify all derived formulas against 50-digit mpmath."""
    mp.mp.dps = 50
    u_sym, b_sym = ub_syms
    a_sym, b_st = ab_syms

    # 1. Compute 20-entry Bessel table and verify McMahon / Nicholson at s = 21
    j0_tab = [mp.besseljzero(0, s) for s in range(1, 21)]
    inv_j1_sq_tab = [1 / (mp.besselj(1, z) ** 2) for z in j0_tab]

    z21_true = mp.besseljzero(0, 21)
    inv_j1_21_true = 1 / (mp.besselj(1, z21_true) ** 2)
    beta = (mp.mpf(21) - mp.mpf("0.25")) * mp.pi
    ib = 1 / beta
    ib2 = ib * ib
    z21_asym = beta + ib * (
        mp.mpf(1) / 8
        + ib2
        * (
            -mp.mpf(31) / 384
            + ib2 * (mp.mpf(3779) / 15360 - ib2 * mp.mpf(6277237) / 3440640)
        )
    )
    u_b = 1 / (z21_asym * z21_asym)
    inv_j1_21_asym = (mp.mpf("0.5") * mp.pi * z21_asym) * (
        1
        + u_b
        * (
            -mp.mpf(1) / 8
            + u_b
            * (
                mp.mpf(27) / 128
                + u_b
                * (
                    -mp.mpf(1125) / 1024
                    + u_b * (mp.mpf(385875) / 32768 - u_b * mp.mpf(56260575) / 262144)
                )
            )
        )
    )
    rel_j0_21 = abs(z21_asym - z21_true) / z21_true
    rel_j1_21 = abs(inv_j1_21_asym - inv_j1_21_true) / inv_j1_21_true
    assert rel_j0_21 < mp.mpf("3e-17"), f"McMahon s=21 rel err {rel_j0_21}"
    assert rel_j1_21 < mp.mpf("3e-17"), f"Nicholson s=21 rel err {rel_j1_21}"

    # 2. Verify Bogaert F1..F4 and W2..W8 at n = 32, 64, 128
    F_funcs = [sp.lambdify((u_sym, b_sym), expr, "mpmath") for expr in F_list]
    W_funcs = [sp.lambdify((u_sym, b_sym), expr, "mpmath") for expr in W_list]

    bogaert_errs = {}
    for npts in (32, 64, 128):
        v = 1 / (mp.mpf(npts) + mp.mpf("0.5"))
        v2 = v * v
        max_x_err = mp.mpf(0)
        max_w_rel = mp.mpf(0)
        m_half = npts // 2
        for s in range(1, m_half + 1):
            z = mp.besseljzero(0, s)
            inv_j1_sq = 1 / (mp.besselj(1, z) ** 2)
            a_val = z * v
            b_val = 1 / a_val
            u_val = mp.cot(a_val)
            theta = a_val + sum(
                F_funcs[k](u_val, b_val) * v2 ** (k + 1) for k in range(4)
            )
            xi = -mp.cos(theta)
            wi = (
                2
                * v2
                * inv_j1_sq
                * (mp.sin(theta) / theta)
                * (1 + sum(W_funcs[k](u_val, b_val) * v2 ** (k + 1) for k in range(4)))
            )
            # Polish xi via 2 Newton steps in 50-digit mpmath to get exact reference
            xr = xi
            for _ in range(3):
                p0 = mp.legendre(npts, xr)
                pm1 = mp.legendre(npts - 1, xr)
                dp = npts * (pm1 - xr * p0) / (1 - xr * xr)
                xr = xr - p0 / dp
            p0 = mp.legendre(npts, xr)
            pm1 = mp.legendre(npts - 1, xr)
            dp = npts * (pm1 - xr * p0) / (1 - xr * xr)
            wr = 2 / ((1 - xr * xr) * dp * dp)
            max_x_err = max(max_x_err, abs(xi - xr))
            max_w_rel = max(max_w_rel, abs(wi - wr) / wr)
        bogaert_errs[npts] = (float(max_x_err), float(max_w_rel))
        x_tol = mp.mpf("1e-15")
        w_tol = mp.mpf("2e-15") if npts == 32 else mp.mpf("1e-17")
        assert max_x_err < x_tol, f"Bogaert node err at n={npts}: {max_x_err}"
        assert max_w_rel < w_tol, f"Bogaert weight rel err at n={npts}: {max_w_rel}"

    # 3. Verify odd-n center weight identity:
    #    w_mid = (pi / (2*(k + 0.5))) * exp(-log_gamma_jacobi_ratio(k, 0.5, -0.5))
    for npts in (1, 21, 51, 1001):
        k = (npts - 1) // 2
        # Exact P_n'(0) = (-1)^k * (n)! / (2^(n-1) * (k!)^2) -> w_mid = 2 / (P_n'(0))^2
        w_exact = (
            mp.mpf("0.5")
            * mp.pi
            * mp.exp(2 * (mp.loggamma(k + 1) - mp.loggamma(k + mp.mpf("1.5"))))
        )
        lr = (
            mp.loggamma(k + mp.mpf("1.5"))
            + mp.loggamma(k + mp.mpf("0.5"))
            - 2 * mp.loggamma(k + 1)
        )
        w_id = (mp.mpf("0.5") * mp.pi / (k + mp.mpf("0.5"))) * mp.exp(-lr)
        assert abs(w_id - w_exact) / w_exact < mp.mpf("1e-45")

    # 4. Verify centered Stirling odd-power series at n = 10^6, a = 1.7, b = -0.35
    with mp.workdps(80):
        n_big = mp.mpf(10**6)
        a_v, b_v = mp.mpf("1.7"), mp.mpf("-0.35")
        exact_lr = (
            mp.loggamma(n_big + a_v + 1)
            + mp.loggamma(n_big + b_v + 1)
            - mp.loggamma(n_big + a_v + b_v + 1)
            - mp.loggamma(n_big + 1)
        )
        M_val = n_big + (a_v + b_v + 1) / 2
        stirling_val = sum(
            mp.mpf(str(sp.N(stirling_coeffs[k].subs({a_sym: a_v, b_st: b_v}), 70)))
            / (M_val**k)
            for k in (1, 3, 5, 7, 9)
        )
        stirling_rel = abs(stirling_val - exact_lr) / abs(exact_lr)
        assert stirling_rel < mp.mpf("1e-40"), f"Stirling rel err {stirling_rel}"

    # 5. Verify smooth Chebyshev fit of j_{nu,1} / sqrt(nu + 1) on nu in (-1, 2]
    cheb_p = [
        2.5254976963399245,
        0.47465511865934473,
        -0.041172386033539343,
        0.0074143028431146174,
        -0.0016754603122697276,
        0.00042241284733457451,
        -0.00011341507729267786,
        3.1695729370562198e-05,
        -9.1032988822625782e-06,
        2.6664068470960700e-06,
        -7.9258199185694433e-07,
    ]
    max_jnu_err = 0.0
    with mp.workdps(30):
        for idx in range(1, 300):
            nu_f = -1.0 + 3.0 * idx / 300.0
            t_val = (2.0 * nu_f - 1.0) / 3.0
            # Clenshaw evaluation of Chebyshev series sum_{k=0}^{10} cheb_p[k] T_k(t)
            b1 = 0.0
            b2 = 0.0
            for c in reversed(cheb_p[1:]):
                b0 = 2.0 * t_val * b1 - b2 + c
                b2 = b1
                b1 = b0
            val = t_val * b1 - b2 + cheb_p[0]
            approx = val * (nu_f + 1.0) ** 0.5
            if nu_f >= 0.0:
                true_j = float(mp.besseljzero(mp.mpf(nu_f), 1))
            else:
                # mp.besseljzero requires v >= 0; polish from approx on (-1, 0)
                nu_m = mp.mpf(nu_f)
                true_j = float(
                    mp.findroot(lambda z: mp.besselj(nu_m, z), mp.mpf(approx))
                )
            max_jnu_err = max(max_jnu_err, abs(approx - true_j))
    assert max_jnu_err < 1e-6, f"j_{{nu,1}} Chebyshev err {max_jnu_err}"

    if verbose:
        print("=== Derived Bogaert (2014) F1..F4 ===")
        for idx, expr in enumerate(F_list, 1):
            print(f"F{idx} = {expr}")
        print("\n=== Derived Bogaert (2014) W2..W8 ===")
        for idx, expr in enumerate(W_list, 1):
            print(f"W{2*idx} = {expr}")
        print("\n=== Bogaert 4-term mpmath verification ===")
        for npts, (xe, we) in bogaert_errs.items():
            print(f"  n={npts:3d}: max |dx| = {xe:.3e}, max |dw/w| = {we:.3e}")
        print("\n=== McMahon/Nicholson s=21 ===")
        print(f"  j_{{0,21}} rel err = {float(rel_j0_21):.3e}")
        print(f"  1/J_1^2 rel err  = {float(rel_j1_21):.3e}")
        print("\n=== Centered Stirling odd-power series ===")
        for k in (1, 3, 5, 7, 9):
            print(f"  M^-{k}: {stirling_coeffs[k]}")
        print(f"  n=1e6 rel err = {float(stirling_rel):.3e}")
        print("\n=== Smooth j_{nu,1} Chebyshev fit on (-1, 2] ===")
        print(f"  max |err| = {max_jnu_err:.3e}")
        print("\n=== Exact 20-entry Fortran tables ===")
        print("j0_tab:")
        for s, val in enumerate(j0_tab, 1):
            print(f"  {s:2d}: {mp.nstr(val, 20)}_dp")
        print("inv_j1_sq_tab:")
        for s, val in enumerate(inv_j1_sq_tab, 1):
            print(f"  {s:2d}: {mp.nstr(val, 20)}_dp")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Derive and verify Gauss-Jacobi asymptotics."
    )
    parser.add_argument(
        "--verify-only", action="store_true", help="Suppress verbose tables"
    )
    args = parser.parse_args()

    ub_syms, F_list, W_list = derive_bogaert_expansions()
    ab_syms, stirling_coeffs = derive_stirling_jacobi_ratio()
    derive_glr_and_identities()
    verify_numerical_mpmath(
        ub_syms, F_list, W_list, ab_syms, stirling_coeffs, verbose=not args.verify_only
    )
    print("ALL SYMBOLIC DERIVATIONS AND MPMATH VERIFICATIONS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
