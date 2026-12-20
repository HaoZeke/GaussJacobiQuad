# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Reference magnitude of nonfinite weights in a named dump.

Each nonfinite weight is polished with one Newton step at dps=30.
A reference past the binary64 maximum overflows that format.
The right endpoint of n=500, alpha=0, beta=1400 is printed on its own.
"""
import math
import struct
import sys
from pathlib import Path

import mpmath as mp

mp.mp.dps = 30
HUGE = mp.mpf(sys.float_info.max)


def load(path):
    data = Path(path).read_bytes()
    off = 0
    rows = []
    while off < len(data):
        n = struct.unpack_from("<i", data, off)[0]
        off += 4
        alpha, beta = struct.unpack_from("<dd", data, off)
        off += 16
        xs = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        ws = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        rows.append((n, alpha, beta, xs, ws))
    return rows


def coeffs(n, alpha, beta):
    ab = alpha + beta
    table = []
    for k in range(1, n):
        rk = mp.mpf(k)
        tw = 2 * rk + ab
        inv = 1 / (2 * (rk + 1) * (rk + ab + 1) * tw)
        cb = (tw + 1) * (alpha * alpha - beta * beta) * inv
        cc = tw * (tw + 1) * (tw + 2) * inv
        cd = 2 * (rk + alpha) * (rk + beta) * (tw + 2) * inv
        table.append((cb, cc, cd))
    return table


def pair(n, alpha, beta, x, table):
    ab = alpha + beta
    amb = alpha - beta
    pm1 = mp.mpf(1)
    p = mp.mpf("0.5") * (amb + (ab + 2) * x)
    if n <= 1:
        return p, mp.mpf("0.5") * (ab + 2)
    for cb, cc, cd in table:
        pa1 = (cb + cc * x) * p - cd * pm1
        pm1 = p
        p = pa1
    rn = mp.mpf(n)
    two = 2 * rn + ab
    pp = (rn * (amb - two * x) * p + 2 * (rn + alpha) * (rn + beta) * pm1) / (
        ((1 - x) * (1 + x)) * two
    )
    return p, pp


def weight_at(n, alpha, beta, x0, table, logc):
    x = mp.mpf(x0)
    p, pp = pair(n, alpha, beta, x, table)
    if pp != 0:
        x = x - p / pp
    _p, pp = pair(n, alpha, beta, x, table)
    fac = (1 - x) * (1 + x)
    logw = logc - mp.log(fac) - 2 * mp.log(abs(pp))
    return x, mp.e ** logw


def main():
    rows = load(sys.argv[1])
    total = 0
    over = 0
    finite = 0
    smallest = None
    endpoint = None
    cache = {}
    for n, alpha, beta, xs, ws in rows:
        key = (n, alpha, beta)
        if key not in cache:
            aa = mp.mpf(alpha)
            bb = mp.mpf(beta)
            logc = (aa + bb + 1) * mp.log(2)
            logc += mp.loggamma(n + aa + 1) + mp.loggamma(n + bb + 1)
            logc -= mp.loggamma(n + aa + bb + 1) + mp.loggamma(n + 1)
            cache[key] = (coeffs(n, aa, bb), logc, aa, bb)
        table, logc, aa, bb = cache[key]
        for i, w in enumerate(ws):
            if math.isfinite(w):
                continue
            total += 1
            root, ref = weight_at(n, aa, bb, xs[i], table, logc)
            if ref > HUGE:
                over += 1
            elif math.isfinite(float(ref)):
                finite += 1
            if smallest is None or ref < smallest[0]:
                smallest = (ref, n, alpha, beta, i + 1, root)
            if n == 500 and alpha == 0.0 and beta == 1400.0 and i == n - 1:
                endpoint = (root, ref)
    print("nonfinite_weights %d" % total)
    print("reference_above_binary64_max %d" % over)
    print("reference_inside_binary64 %d" % finite)
    if smallest is not None:
        ref, n, alpha, beta, slot, root = smallest
        print(
            "smallest_reference n %d alpha %s beta %s slot %d log10 %s"
            % (n, alpha, beta, slot, mp.nstr(mp.log10(ref), 8, strip_zeros=False))
        )
    if endpoint is not None:
        root, ref = endpoint
        print("endpoint n 500 alpha 0 beta 1400")
        print("endpoint_root %s" % mp.nstr(root, 20, strip_zeros=False))
        print("endpoint_weight %s" % mp.nstr(ref, 8, strip_zeros=False))
        print("endpoint_log10 %s" % mp.nstr(mp.log10(ref), 8, strip_zeros=False))
        print("binary64_max %s" % mp.nstr(HUGE, 6, strip_zeros=False))


if __name__ == "__main__":
    main()
