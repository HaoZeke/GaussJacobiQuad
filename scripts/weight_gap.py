"""Largest relative weight gap on bitwise-matching finite nodes.

A pair is counted when the nodes are equal as float64 values,
both weights are finite, and at least one magnitude reaches 1e-280.
The gap is abs(tip-develop)/max(abs(tip), abs(develop)).
Underflow pairs, both magnitudes under 1e-280, are counted apart.

python3 scripts/weight_gap.py tip.bin dev.bin
"""
import math
import struct
import sys
from pathlib import Path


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


def main():
    tip = {(n, a, b): (xs, ws) for n, a, b, xs, ws in load(sys.argv[1])}
    dev = {(n, a, b): (xs, ws) for n, a, b, xs, ws in load(sys.argv[2])}
    worst = 0.0
    where = None
    n_pair = 0
    n_under = 0
    for key, (xs, ws) in tip.items():
        if key not in dev:
            continue
        xd, wd = dev[key]
        n, alpha, beta = key
        for i in range(n):
            if xs[i] != xd[i]:
                continue
            wt = ws[i]
            dd = wd[i]
            if not (math.isfinite(wt) and math.isfinite(dd)):
                continue
            if abs(wt) < 1e-280 and abs(dd) < 1e-280:
                n_under += 1
                continue
            denom = max(abs(wt), abs(dd))
            gap = abs(wt - dd) / denom
            n_pair += 1
            if gap > worst:
                worst = gap
                where = (n, alpha, beta, i + 1, wt, dd)
    print("pairs %d underflow %d worst %.6e" % (n_pair, n_under, worst))
    if where is not None:
        n, alpha, beta, slot, wt, dd = where
        print("worst n %d alpha %.16g beta %.16g slot %d" % (n, alpha, beta, slot))
        print("tip %.16e dev %.16e" % (wt, dd))


if __name__ == "__main__":
    main()
