"""Binary64 Newton steps and a stemr distance for one dumped slot.

The recurrence rescales a product that leaves the normal range,
the same way the Sturm count does.
lapack_driver stemr is the symmetric-tridiagonal eigensolver.
Usage: python3 scripts/binary64_floor.py n alpha beta slot dump.bin
"""
import math
import struct
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jacobi_analytic_dps30 import polished_weight


def load_one(path, n, alpha, beta):
    data = Path(path).read_bytes()
    off = 0
    while off < len(data):
        nn = struct.unpack_from("<i", data, off)[0]
        off += 4
        a, b = struct.unpack_from("<dd", data, off)
        off += 16
        xs = struct.unpack_from("<" + "d" * nn, data, off)
        off += 8 * nn
        off += 8 * nn
        if nn == n and a == alpha and b == beta:
            return xs
    raise SystemExit("row missing")


def pair(n, alpha, beta, x):
    ab = alpha + beta
    amb = alpha - beta
    pm1 = 1.0
    p = 0.5 * (amb + (ab + 2.0) * x)
    for k in range(1, n):
        rk = float(k)
        tw = 2.0 * rk + ab
        inv = 1.0 / (2.0 * (rk + 1.0) * (rk + ab + 1.0) * tw)
        cb = (tw + 1.0) * (alpha * alpha - beta * beta) * inv
        cc = tw * (tw + 1.0) * (tw + 2.0) * inv
        cd = 2.0 * (rk + alpha) * (rk + beta) * (tw + 2.0) * inv
        pa = (cb + cc * x) * p - cd * pm1
        apa = abs(pa)
        if apa > 1.0e150 or (apa > 0.0 and apa < 1.0e-150):
            fac = 1.0 / apa
            pa *= fac
            p *= fac
            pm1 *= fac
        pm1 = p
        p = pa
    rn = float(n)
    two = 2.0 * rn + ab
    one = (1.0 - x) * (1.0 + x)
    pp = (rn * (amb - two * x) * p + 2.0 * (rn + alpha) * (rn + beta) * pm1) / (one * two)
    return p, pp


def ulps(x, root):
    rf = float(root)
    step = math.ulp(rf)
    return abs(x - rf) / step


def jacobi_tridiag(n, alpha, beta):
    ab = alpha + beta
    diag = np.empty(n)
    off = np.empty(n - 1)
    abi = 2.0 + ab
    diag[0] = (beta - alpha) / abi
    off[0] = 4.0 * (1.0 + alpha) * (1.0 + beta) / ((abi + 1.0) * abi * abi)
    a2b2 = beta * beta - alpha * alpha
    for idx in range(2, n + 1):
        abi = 2.0 * idx + ab
        diag[idx - 1] = a2b2 / ((abi - 2.0) * abi)
        abi2 = abi * abi
        if idx < n:
            off[idx - 1] = 4.0 * idx * (idx + alpha) * (idx + beta) * (idx + ab) / ((abi2 - 1.0) * abi2)
    off = np.sqrt(off)
    return diag, off


def main():
    n = int(sys.argv[1])
    alpha = float(sys.argv[2])
    beta = float(sys.argv[3])
    slot = int(sys.argv[4])
    xs = load_one(sys.argv[5], n, alpha, beta)
    x = xs[slot - 1]
    root, _w = polished_weight(n, alpha, beta, x)
    print("start", x, "ulps", ulps(x, root), "abs", abs(x - float(root)))
    for it in range(6):
        p, pp = pair(n, alpha, beta, x)
        dx = -p / pp
        x = x + dx
        print("iter", it + 1, "dx", dx, "x", x, "ulps", ulps(x, root))
    diag, off = jacobi_tridiag(n, alpha, beta)
    ev = eigh_tridiagonal(diag, off, lapack_driver="stemr")
    vals = ev[0]
    # nearest eigenvalue to the dps=30 root
    rf = float(root)
    j = int(np.argmin(np.abs(vals - rf)))
    print("stemr", vals[j], "ulps", ulps(vals[j], root), "index", j)


if __name__ == "__main__":
    main()
