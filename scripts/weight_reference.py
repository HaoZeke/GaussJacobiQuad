# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Weights against a dps=30 Jacobi reference.

The tip dump and the develop dump cover scripts/fired_rows.txt.
scripts/dump_stream.f90 writes both dumps.
A slot is scored when the tip fails the develop comparison,
or when the tip or develop fails the dps=30 rule.
Above 1e-280, a failure is over 8 ulps and over 1e-15 absolute.
Below 1e-280, a failure is over 16 ulps.
The develop-nonfinite rows compare the tip node with the dps=30 root.
The tolerance is 1e-15*(1+abs(x)).
A worse slot fails that rule while develop passes it.
The finite-worse cap is 2.28e-13 relative to develop.
Of the below-1e-280 develop-comparison slots, the script counts
how many sit within 16 ulps of the dps=30 weight.
Each remaining slot prints the tip ulp distance and the develop ulp distance.
The same line prints tip_weight, develop_weight, and reference_weight.
abs_gap is abs(tip_weight - reference_weight).
"""
import math
import os
import random
import struct
import sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import mpmath as mp

SEED = 20261219
SAMPLE = 10000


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
        ws = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        rows[(n, alpha, beta)] = (xs, ws)
    return rows


def ulp_gap(got, ref):
    step = math.ulp(ref)
    if step == 0.0:
        return 0.0 if got == ref else math.inf
    return abs(got - ref) / step


def mag_bin(w):
    if not math.isfinite(w):
        return "nonfinite"
    aw = abs(w)
    if aw == 0.0:
        return "zero"
    if aw < 1e-280:
        return "below-280"
    if aw < 1e-100:
        return "below-100"
    if aw < 1e-20:
        return "below-20"
    if aw < 1.0:
        return "below-1"
    return "above-1"


def slot_fail(got, ref, band):
    if band == "auto":
        if (not math.isfinite(ref)) or abs(ref) >= 1e-280:
            band = "above"
        else:
            band = "below"
    if not math.isfinite(ref):
        return (not math.isfinite(got)), band
    if not math.isfinite(got):
        return True, band
    if band == "above":
        gap = ulp_gap(got, ref)
        return (gap > 8.0 and abs(got - ref) > 1e-15), band
    return ulp_gap(got, ref) > 16.0, band


def as_float(value):
    try:
        out = float(value)
    except OverflowError:
        return math.inf if value > 0 else -math.inf
    if math.isfinite(out):
        return out
    return math.inf if value > 0 else -math.inf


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


def polish(n, alpha, beta, x0, table, logc):
    x = mp.mpf(x0)
    p, pp = pair(n, alpha, beta, x, table)
    if pp != 0:
        x = x - p / pp
    _p, pp = pair(n, alpha, beta, x, table)
    fac = (1 - x) * (1 + x)
    logw = logc - mp.log(fac) - 2 * mp.log(abs(pp))
    return x, mp.e ** logw


def blank():
    return {
        "n_above": 0,
        "n_below": 0,
        "above_tip": 0,
        "above_dev": 0,
        "below_tip": 0,
        "below_dev": 0,
        "worse": 0,
        "oracle": 0,
        "oracle_near": 0,
        "oracle_over": 0,
        "worst_ulps": 0.0,
        "worst_abs": 0.0,
        "worst_slot": "",
        "worst_node": 0.0,
        "worst_node_slot": "",
    }


def add_score(bucket, got, ref, dev, dev_finite, band, label):
    bad, band = slot_fail(got, ref, band)
    dev_bad = False
    if dev_finite:
        dev_bad, _band = slot_fail(dev, ref, band)
    if band == "above":
        bucket["n_above"] += 1
        if bad:
            bucket["above_tip"] += 1
        if dev_finite and dev_bad:
            bucket["above_dev"] += 1
    else:
        bucket["n_below"] += 1
        if bad:
            bucket["below_tip"] += 1
        if dev_finite and dev_bad:
            bucket["below_dev"] += 1
    if bad and dev_finite and not dev_bad:
        bucket["worse"] += 1
    if bad and math.isfinite(got) and math.isfinite(ref):
        gap = ulp_gap(got, ref)
        if gap > bucket["worst_ulps"]:
            bucket["worst_ulps"] = gap
            bucket["worst_abs"] = abs(got - ref)
            bucket["worst_slot"] = label


def vs_develop_fail(wtip, wdev, xd):
    if not math.isfinite(wtip):
        return False
    if (not math.isfinite(xd)) or (not math.isfinite(wdev)):
        return False
    if max(abs(wtip), abs(wdev)) >= 1e-280:
        return ulp_gap(wtip, wdev) > 8.0 and abs(wtip - wdev) > 1e-15
    return wdev != 0.0 and ulp_gap(wtip, wdev) > 16.0


def work(task):
    mp.mp.dps = 30
    n, alpha, beta, slots = task
    aa = mp.mpf(alpha)
    bb = mp.mpf(beta)
    logc = (aa + bb + 1) * mp.log(2)
    logc += mp.loggamma(n + aa + 1) + mp.loggamma(n + bb + 1)
    logc -= mp.loggamma(n + aa + bb + 1) + mp.loggamma(n + 1)
    table = coeffs(n, aa, bb)
    out = blank()
    out["inside_above"] = 0
    out["inside_below"] = 0
    out["above_no_worse"] = 0
    out["below_no_worse"] = 0
    out["worse_outside"] = 0
    out["worse_in_above"] = 0
    out["worse_in_below"] = 0
    out["worse_above"] = 0
    out["worse_below"] = 0
    out["rel_over"] = 0
    out["max_rel"] = 0.0
    out["max_rel_slot"] = ""
    out["max_abs_tip"] = 0.0
    out["max_abs_dev"] = 0.0
    out["nodes_same"] = 0
    out["nodes_differ"] = 0
    out["worse_rows"] = []
    out["below_within"] = 0
    out["below_rest"] = []
    for i, x, xdev, wtip, wdev, dev_finite, vs_band, dev_nonfinite in slots:
        root, ref_m = polish(n, aa, bb, x, table, logc)
        ref = as_float(ref_m)
        label = "%d %s %s %d" % (n, alpha, beta, i + 1)
        tip_bad, band = slot_fail(wtip, ref, "auto")
        dev_bad = False
        if dev_finite:
            dev_bad, _band = slot_fail(wdev, ref, band)
        elif math.isfinite(ref):
            dev_bad = True
        if vs_band or tip_bad or dev_bad:
            add_score(out, wtip, ref, wdev, dev_finite, band, label)
        worse = tip_bad and dev_finite and (not dev_bad)
        if vs_band == "above":
            out["inside_above"] += 1
            if worse:
                out["worse_in_above"] += 1
            else:
                out["above_no_worse"] += 1
        elif vs_band == "below":
            out["inside_below"] += 1
            if worse:
                out["worse_in_below"] += 1
            else:
                out["below_no_worse"] += 1
            if math.isfinite(wtip) and math.isfinite(ref):
                tip_u = ulp_gap(wtip, ref)
            else:
                tip_u = math.inf
            if math.isfinite(wdev) and math.isfinite(ref):
                dev_u = ulp_gap(wdev, ref)
            else:
                dev_u = math.inf
            if tip_u <= 16.0:
                out["below_within"] += 1
            else:
                if math.isfinite(wtip) and math.isfinite(ref):
                    gap = abs(wtip - ref)
                else:
                    gap = math.inf
                out["below_rest"].append(
                    (tip_u, dev_u, label, wtip, wdev, ref, gap)
                )
        elif worse:
            out["worse_outside"] += 1
        if worse:
            if band == "above":
                out["worse_above"] += 1
            else:
                out["worse_below"] += 1
            if math.isfinite(wtip) and math.isfinite(wdev) and wdev != 0.0:
                rel = abs(wtip - wdev) / abs(wdev)
            else:
                rel = math.inf
            if rel > 2.28e-13:
                out["rel_over"] += 1
            if rel > out["max_rel"]:
                out["max_rel"] = rel
                out["max_rel_slot"] = label
            if math.isfinite(ref) and math.isfinite(wtip):
                abs_tip = abs(wtip - ref)
            else:
                abs_tip = math.inf
            if math.isfinite(ref) and math.isfinite(wdev):
                abs_dev = abs(wdev - ref)
            else:
                abs_dev = math.inf
            if abs_tip > out["max_abs_tip"]:
                out["max_abs_tip"] = abs_tip
            if abs_dev > out["max_abs_dev"]:
                out["max_abs_dev"] = abs_dev
            same = x == xdev
            if same:
                out["nodes_same"] += 1
            else:
                out["nodes_differ"] += 1
            out["worse_rows"].append((rel, label, band, abs_tip, abs_dev, int(same)))
        if dev_nonfinite and math.isfinite(wtip):
            out["oracle"] += 1
            root_f = as_float(root)
            err = abs(x - root_f) if math.isfinite(root_f) else math.inf
            tol = 1e-15 * (1.0 + abs(x))
            if err <= tol:
                out["oracle_near"] += 1
            else:
                out["oracle_over"] += 1
            if err > out["worst_node"]:
                out["worst_node"] = err
                out["worst_node_slot"] = label
    return out


def merge(dst, src):
    for key in (
        "n_above",
        "n_below",
        "above_tip",
        "above_dev",
        "below_tip",
        "below_dev",
        "worse",
        "oracle",
        "oracle_near",
        "oracle_over",
        "inside_above",
        "inside_below",
        "above_no_worse",
        "below_no_worse",
        "worse_outside",
        "worse_in_above",
        "worse_in_below",
        "worse_above",
        "worse_below",
        "rel_over",
        "nodes_same",
        "nodes_differ",
    ):
        dst[key] += src[key]
    dst["worse_rows"].extend(src["worse_rows"])
    dst["below_within"] += src["below_within"]
    dst["below_rest"].extend(src["below_rest"])
    if src["max_rel"] > dst["max_rel"]:
        dst["max_rel"] = src["max_rel"]
        dst["max_rel_slot"] = src["max_rel_slot"]
    if src["max_abs_tip"] > dst["max_abs_tip"]:
        dst["max_abs_tip"] = src["max_abs_tip"]
    if src["max_abs_dev"] > dst["max_abs_dev"]:
        dst["max_abs_dev"] = src["max_abs_dev"]
    if src["worst_ulps"] > dst["worst_ulps"]:
        dst["worst_ulps"] = src["worst_ulps"]
        dst["worst_abs"] = src["worst_abs"]
        dst["worst_slot"] = src["worst_slot"]
    if src["worst_node"] > dst["worst_node"]:
        dst["worst_node"] = src["worst_node"]
        dst["worst_node_slot"] = src["worst_node_slot"]


def allocate(bins, total):
    sizes = {name: len(items) for name, items in bins.items() if items}
    raw = {name: total * sizes[name] / sum(sizes.values()) for name in sizes}
    quota = {name: int(math.floor(raw[name])) for name in sizes}
    left = total - sum(quota.values())
    order = sorted(sizes, key=lambda name: raw[name] - quota[name], reverse=True)
    while left:
        moved = False
        for name in order:
            if left == 0:
                break
            if quota[name] < sizes[name]:
                quota[name] += 1
                left -= 1
                moved = True
        if not moved:
            break
    rng = random.Random(SEED)
    picked = []
    for name, items in bins.items():
        k = min(quota.get(name, 0), len(items))
        picked.extend(rng.sample(items, k))
    return picked, quota


def main():
    tip = load(sys.argv[1])
    dev = load(sys.argv[2])
    above_fail = 0
    below_over = 0
    tasks = []
    fired_slots = 0
    for key, (xs, ws) in tip.items():
        if key not in dev:
            continue
        xd, wd = dev[key]
        n, alpha, beta = key
        slots = []
        for i in range(n):
            fired_slots += 1
            vs_band = ""
            if vs_develop_fail(ws[i], wd[i], xd[i]):
                if max(abs(ws[i]), abs(wd[i])) >= 1e-280:
                    vs_band = "above"
                    above_fail += 1
                else:
                    vs_band = "below"
                    below_over += 1
            dev_finite = math.isfinite(xd[i]) and math.isfinite(wd[i])
            dev_nonfinite = not dev_finite
            slots.append((i, xs[i], xd[i], ws[i], wd[i], dev_finite, vs_band, dev_nonfinite))
        tasks.append((n, alpha, beta, slots))
    print("fired_slots %d" % fired_slots, flush=True)
    print("vs_develop_above_fail %d" % above_fail, flush=True)
    print("vs_develop_below_over16 %d" % below_over, flush=True)
    print("rows %d" % len(tasks), flush=True)
    totals = blank()
    totals["inside_above"] = 0
    totals["inside_below"] = 0
    totals["above_no_worse"] = 0
    totals["below_no_worse"] = 0
    totals["worse_outside"] = 0
    totals["worse_in_above"] = 0
    totals["worse_in_below"] = 0
    totals["worse_above"] = 0
    totals["worse_below"] = 0
    totals["rel_over"] = 0
    totals["max_rel"] = 0.0
    totals["max_rel_slot"] = ""
    totals["max_abs_tip"] = 0.0
    totals["max_abs_dev"] = 0.0
    totals["nodes_same"] = 0
    totals["nodes_differ"] = 0
    totals["worse_rows"] = []
    totals["below_within"] = 0
    totals["below_rest"] = []
    done = 0
    workers = int(os.environ.get("REF_WORKERS", "6"))
    with Pool(workers) as pool:
        for part in pool.imap_unordered(work, tasks, chunksize=1):
            merge(totals, part)
            done += 1
            if done % 25 == 0:
                print("rows_done %d" % done, flush=True)
    print("scored_slots %d" % (totals["n_above"] + totals["n_below"]))
    print("above_fail_inside_scored %d" % totals["inside_above"])
    print("below_over16_inside_scored %d" % totals["inside_below"])
    print("n_above %d" % totals["n_above"])
    print("n_below %d" % totals["n_below"])
    print("tip_over8_and_over_1e15 %d" % totals["above_tip"])
    print("develop_over8_and_over_1e15 %d" % totals["above_dev"])
    print("tip_over16 %d" % totals["below_tip"])
    print("develop_over16 %d" % totals["below_dev"])
    print("tip_worse_where_develop_finite %d" % totals["worse"])
    print(
        "worst_ulps %.6e abs %.6e slot %s"
        % (totals["worst_ulps"], totals["worst_abs"], totals["worst_slot"])
    )
    print("develop_nonfinite %d" % totals["oracle"])
    print("tip_node_within_dps30 %d" % totals["oracle_near"])
    print("tip_node_over_dps30 %d" % totals["oracle_over"])
    print(
        "worst_node_abs %.6e slot %s"
        % (totals["worst_node"], totals["worst_node_slot"])
    )
    print("worse_above %d" % totals["worse_above"])
    print("worse_below %d" % totals["worse_below"])
    print("above_fail_no_worse %d" % totals["above_no_worse"])
    print("below_over16_no_worse %d" % totals["below_no_worse"])
    print("worse_in_above %d" % totals["worse_in_above"])
    print("worse_in_below %d" % totals["worse_in_below"])
    print("worse_outside %d" % totals["worse_outside"])
    print("nodes_bit_identical %d" % totals["nodes_same"])
    print("nodes_differ %d" % totals["nodes_differ"])
    print(
        "max_rel %.6e slot %s" % (totals["max_rel"], totals["max_rel_slot"])
    )
    print("max_abs_tip %.6e" % totals["max_abs_tip"])
    print("max_abs_dev %.6e" % totals["max_abs_dev"])
    print("rel_over_cap %d" % totals["rel_over"])
    print("finite_worse_cap 2.28e-13")
    print("below_over16_within_16_dps30 %d" % totals["below_within"])
    print("below_over16_outside_16_dps30 %d" % len(totals["below_rest"]))
    for tip_u, dev_u, label, wtip, wdev, ref, gap in sorted(
        totals["below_rest"], key=lambda row: (-row[0], row[2])
    ):
        print(
            "below_rest %s tip_ulps %.6e develop_ulps %.6e "
            "tip_weight %.16e develop_weight %.16e "
            "reference_weight %.16e abs_gap %.6e"
            % (label, tip_u, dev_u, wtip, wdev, ref, gap)
        )
    for rel, label, band, abs_tip, abs_dev, same in sorted(
        totals["worse_rows"], key=lambda row: (-row[0], row[1])
    ):
        print(
            "worse_slot %s %s %.6e %.6e %.6e %d"
            % (band, label, rel, abs_tip, abs_dev, same)
        )


if __name__ == "__main__":
    os.environ["OMP_NUM_THREADS"] = "1"
    main()
