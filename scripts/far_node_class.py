# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Classify fired nodes that differ from develop by more than 1e8 ulps.

The first argument is the tip commit.
The next two arguments are the tip dump and the develop dump.
A slot is counted when the tip node and the develop node differ
by more than 1e8 units in the last place of the develop node.
The class uses one Newton update at dps=30.
That update is the same step as scripts/jacobi_analytic_dps30.py.
develop-broken means the develop step misses 1e-15*(1+abs(x)).
node-ok means the develop node passes that test.
tip_pass means the tip node passes that test.
develop_pass_tip_far counts a node-ok slot in this set.

python3 scripts/far_node_class.py TIP tip.bin dev.bin
"""
import math
import os
import struct
import sys
from multiprocessing import Pool
from pathlib import Path

import mpmath as mp


def load(path):
    data = Path(path).read_bytes()
    off = 0
    rows = {}
    while off < len(data):
        n = struct.unpack_from("<i", data, off)[0]
        off += 4
        alpha, beta = struct.unpack_from("<dd", data, off)
        off += 16
        xs = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        off += 8 * n
        rows[(n, alpha, beta)] = xs
    return rows


def ulps(got, ref):
    if not (math.isfinite(got) and math.isfinite(ref)):
        return math.inf
    if got == ref:
        return 0.0
    step = math.ulp(ref)
    if step == 0.0:
        return math.inf
    return abs(got - ref) / step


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


def newton_step(n, alpha, beta, x, table):
    if not math.isfinite(x):
        return math.inf
    xm = mp.mpf(repr(x))
    p, pp = pair(n, alpha, beta, xm, table)
    if pp == 0:
        return math.inf
    nxt = xm - p / pp
    try:
        nxt_f = float(nxt)
    except OverflowError:
        return math.inf
    if not math.isfinite(nxt_f):
        return math.inf
    return abs(x - nxt_f)


def passes(x, step):
    if not math.isfinite(x) or not math.isfinite(step):
        return False
    return step <= 1e-15 * (1.0 + abs(x))


def work(task):
    mp.mp.dps = 30
    n, alpha, beta, slots = task
    xs = TIP[(n, alpha, beta)]
    xd = DEV[(n, alpha, beta)]
    aa = mp.mpf(alpha)
    bb = mp.mpf(beta)
    table = coeffs(n, aa, bb)
    broken = 0
    ok = 0
    tip_pass = 0
    tip_fail = 0
    bad = 0
    shown = []
    for i in slots:
        dev_ok = passes(xd[i], newton_step(n, aa, bb, xd[i], table))
        tip_ok = passes(xs[i], newton_step(n, aa, bb, xs[i], table))
        if dev_ok:
            ok += 1
            bad += 1
            if len(shown) < 8:
                shown.append((n, alpha, beta, i + 1, xs[i], xd[i]))
        else:
            broken += 1
        if tip_ok:
            tip_pass += 1
        else:
            tip_fail += 1
            if len(shown) < 8:
                shown.append((n, alpha, beta, i + 1, xs[i], xd[i]))
    return broken, ok, tip_pass, tip_fail, bad, shown


def init_worker(tip_path, dev_path):
    global TIP, DEV
    TIP = load(tip_path)
    DEV = load(dev_path)


def main():
    tip_sha = sys.argv[1]
    tip_path = sys.argv[2]
    dev_path = sys.argv[3]
    tip = load(tip_path)
    dev = load(dev_path)
    tasks = []
    slots = 0
    for key, xs in tip.items():
        if key not in dev:
            continue
        xd = dev[key]
        picked = [i for i in range(key[0]) if ulps(xs[i], xd[i]) > 1e8]
        if not picked:
            continue
        slots += len(picked)
        tasks.append((key[0], key[1], key[2], picked))
    print("tip %s" % tip_sha, flush=True)
    print("slots %d" % slots, flush=True)
    print("rows %d" % len(tasks), flush=True)
    broken = ok = tip_pass = tip_fail = bad = 0
    shown = []
    workers = int(os.environ.get("FAR_WORKERS", "6"))
    done = 0
    with Pool(workers, initializer=init_worker, initargs=(tip_path, dev_path)) as pool:
        for part in pool.imap_unordered(work, tasks, chunksize=1):
            broken += part[0]
            ok += part[1]
            tip_pass += part[2]
            tip_fail += part[3]
            bad += part[4]
            shown.extend(part[5])
            done += 1
            if done % 25 == 0:
                print("rows_done %d" % done, file=sys.stderr, flush=True)
    print("develop_broken %d" % broken)
    print("node_ok %d" % ok)
    print("tip_pass %d" % tip_pass)
    print("tip_fail %d" % tip_fail)
    print("develop_pass_tip_far %d" % bad)
    for n, alpha, beta, slot, xt, xd in shown[:16]:
        print(
            "example %d %.16g %.16g %d tip %.16e develop %.16e"
            % (n, alpha, beta, slot, xt, xd)
        )


if __name__ == "__main__":
    os.environ["OMP_NUM_THREADS"] = "1"
    main()
