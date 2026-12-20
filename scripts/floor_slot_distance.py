# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Distance of listed nodes from a dps=30 Jacobi root.

Reads two stream dumps, tip then develop, and a slot list.
Each slot line is n, alpha, beta, and a 1-based index.
A short decimal matches the dump row within one binary64 step.
The root is one Newton step of polished_weight
from scripts/jacobi_analytic_dps30.py.
Ulps use the unit in the last place of that root.
The acceptance bound is 1e-15*(1+|x|).
--select writes each finite node more than 8 ulps from develop.
"""
import math
import os
import struct
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jacobi_analytic_dps30 import polished_weight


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
        off += 8 * n
        rows.append((n, alpha, beta, xs))
    return rows


def index_rows(rows):
    out = {}
    for n, alpha, beta, xs in rows:
        out[(n, alpha, beta)] = xs
    return out


def resolve(table, n, alpha, beta):
    exact = (n, alpha, beta)
    if exact in table:
        return table[exact]
    hits = []
    for (nn, aa, bb), xs in table.items():
        if nn != n:
            continue
        if abs(aa - alpha) > 2.0e-16 * max(1.0, abs(alpha)):
            continue
        if abs(bb - beta) > 2.0e-16 * max(1.0, abs(beta)):
            continue
        hits.append(xs)
    if len(hits) != 1:
        raise KeyError((n, alpha, beta, len(hits)))
    return hits[0]


def ulps(x, root):
    root_f = float(root)
    if x == root_f:
        return 0.0
    step = math.ulp(root_f)
    if step == 0.0:
        return math.inf
    return abs(x - root_f) / step


def node_ulps(got, ref):
    if not (math.isfinite(got) and math.isfinite(ref)):
        return math.inf
    if got == ref:
        return 0.0
    step = math.ulp(ref)
    if step == 0.0:
        return math.inf
    return abs(got - ref) / step


def select(tip_path, dev_path):
    tip = index_rows(load(tip_path))
    dev = index_rows(load(dev_path))
    nsel = 0
    for key, xs in tip.items():
        if key not in dev:
            continue
        xd = dev[key]
        npts, alpha, beta = key
        for i in range(npts):
            if node_ulps(xs[i], xd[i]) <= 8.0:
                continue
            print("%d %.17g %.17g %d" % (npts, alpha, beta, i + 1))
            nsel += 1
    print("selected %d" % nsel, file=sys.stderr)


def score_line(line):
    n_s, a_s, b_s, slot_s = line.split()
    n = int(n_s)
    alpha = float(a_s)
    beta = float(b_s)
    slot = int(slot_s)
    x_tip = resolve(TIP, n, alpha, beta)[slot - 1]
    x_dev = resolve(DEV, n, alpha, beta)[slot - 1]
    root, _weight = polished_weight(n, alpha, beta, x_tip)
    err = abs(x_tip - float(root))
    tol = 1e-15 * (1.0 + abs(x_tip))
    tu = ulps(x_tip, root)
    du = ulps(x_dev, root)
    text = "%d %.10g %.10g %d %.3f %.3f %.6e %.6e" % (
        n,
        alpha,
        beta,
        slot,
        tu,
        du,
        err,
        tol,
    )
    return text, int(err > tol), int(tu > du)


def init_worker(tip_path, dev_path):
    global TIP, DEV
    TIP = index_rows(load(tip_path))
    DEV = index_rows(load(dev_path))


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "--select":
        select(sys.argv[2], sys.argv[3])
        return
    if len(sys.argv) != 4:
        raise SystemExit(
            "usage: floor_slot_distance.py tip.bin dev.bin slots.txt"
        )
    lines = [
        line
        for line in Path(sys.argv[3]).read_text().splitlines()
        if line.strip()
    ]
    print("n alpha beta slot tip_ulps dev_ulps abs_err tol")
    nfail = 0
    nworse = 0
    workers = int(os.environ.get("FLOOR_WORKERS", "1"))
    if workers > 1:
        with Pool(
            workers, initializer=init_worker, initargs=(sys.argv[1], sys.argv[2])
        ) as pool:
            for text, fail, worse in pool.imap(score_line, lines, chunksize=8):
                if fail:
                    nfail += 1
                nworse += worse
                print(text, flush=True)
    else:
        init_worker(sys.argv[1], sys.argv[2])
        for line in lines:
            text, fail, worse = score_line(line)
            if fail:
                nfail += 1
            nworse += worse
            print(text)
    print("slots", len(lines))
    print("over_tolerance", nfail)
    print("tip_ulps_above_develop", nworse)


if __name__ == "__main__":
    main()
