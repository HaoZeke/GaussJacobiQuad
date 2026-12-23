# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""30-digit Jacobi weight at a Newton-polished root.

The reference is the Jacobi weight
    exp(log C - log((1-x)*(1+x)) - 2*log(|P'(x)|))
evaluated at one Newton step from the supplied node. P and P' come from the
three-term recurrence and DLMF 18.9.17. mpmath precision is dps=30.

    log C = (alpha+beta+1)*log(2) + loggamma(n+alpha+1) + loggamma(n+beta+1)
            - loggamma(n+alpha+beta+1) - loggamma(n+1)
"""
import argparse

import mpmath as mp


def jacobi_pair(n, alpha, beta, x):
    """Return P_n(x), P_{n-1}(x), P'_n(x) at the current precision."""
    ab = alpha + beta
    amb = alpha - beta
    pm1 = mp.mpf(1)
    p = mp.mpf("0.5") * (amb + (ab + 2) * x)
    if n <= 1:
        pp = mp.mpf("0.5") * (ab + 2)
        return p, pm1, pp
    for k in range(1, n):
        rk = mp.mpf(k)
        tw = 2 * rk + ab
        inv = 1 / (2 * (rk + 1) * (rk + ab + 1) * tw)
        cb = (tw + 1) * (alpha * alpha - beta * beta) * inv
        cc = tw * (tw + 1) * (tw + 2) * inv
        cd = 2 * (rk + alpha) * (rk + beta) * (tw + 2) * inv
        pa1 = (cb + cc * x) * p - cd * pm1
        pm1 = p
        p = pa1
    rn = mp.mpf(n)
    two = 2 * rn + ab
    # The NIST Digital Library of Mathematical Functions
    # 18.9.17 keeps the parameters and writes the derivative
    # from P_n and P_{n-1}.
    pp = (rn * (amb - two * x) * p + 2 * (rn + alpha) * (rn + beta) * pm1) / (
        ((1 - x) * (1 + x)) * two
    )
    return p, pm1, pp


def polished_weight(n, alpha, beta, x0):
    """One Newton step, then the Jacobi weight at that root."""
    mp.mp.dps = 30
    n = int(n)
    alpha = mp.mpf(alpha)
    beta = mp.mpf(beta)
    x = mp.mpf(x0)
    p, _pm1, pp = jacobi_pair(n, alpha, beta, x)
    if pp != 0:
        x = x - p / pp
    _p, _pm1, pp = jacobi_pair(n, alpha, beta, x)
    logc = (
        (alpha + beta + 1) * mp.log(2)
        + mp.loggamma(n + alpha + 1)
        + mp.loggamma(n + beta + 1)
        - mp.loggamma(n + alpha + beta + 1)
        - mp.loggamma(n + 1)
    )
    fac = (1 - x) * (1 + x)
    logw = logc - mp.log(fac) - 2 * mp.log(abs(pp))
    return x, mp.e**logw


def main():
    parser = argparse.ArgumentParser(
        description="30-digit Jacobi weight at a polished root."
    )
    parser.add_argument("--npts", type=int, required=True)
    parser.add_argument("--alpha", required=True)
    parser.add_argument("--beta", required=True)
    parser.add_argument("--x", required=True)
    args = parser.parse_args()
    root, weight = polished_weight(args.npts, args.alpha, args.beta, args.x)
    mp.mp.dps = 30
    print("dps 30")
    print(f"root {mp.nstr(root, 30, strip_zeros=False)}")
    print(f"weight {mp.nstr(weight, 30, strip_zeros=False)}")


if __name__ == "__main__":
    main()
