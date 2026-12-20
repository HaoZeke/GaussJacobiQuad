"""Rounding class of dumped nodes and weights.

A fired-row weight must be finite.
Above 1e-280 a failing pair is over 8 ulps and over 1e-15 absolute.
Below 1e-280, over 16 ulps fails when the develop weight is nonzero.
Named slots print weight ulps against the reference literal.
Node ulps for those slots use the reference node.
A develop non-finite slot with a finite tip weight is counted apart.
A finite develop node in that class is compared with the tip node.
The tolerance is 1e-15*(1+abs(x)).
The script also prints one ulp of 1.0 and eight ulps of 1.0.
The first argument is the tip commit.
The next two arguments are the tip dump and the develop dump.

python3 scripts/rounding_class.py TIP tip.bin dev.bin
"""
import math
import struct
import sys
from pathlib import Path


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
    if not (math.isfinite(got) and math.isfinite(ref)):
        return math.nan
    step = math.ulp(ref)
    if step == 0.0:
        return 0.0 if got == ref else math.nan
    return abs(got - ref) / step


def show(value):
    if not math.isfinite(value):
        return "nonfinite"
    return "%.17g" % value


def main():
    print("tip %s" % sys.argv[1])
    tip = load(sys.argv[2])
    dev = load(sys.argv[3])
    tip_nonfinite = 0
    above = 0
    above_fail = 0
    below = 0
    below_over = 0
    below_dev_zero = 0
    oracle = 0
    oracle_finite = 0
    oracle_node = 0
    for key, (xs, ws) in tip.items():
        if key not in dev:
            continue
        xd, wd = dev[key]
        for i in range(key[0]):
            if not math.isfinite(ws[i]):
                tip_nonfinite += 1
                continue
            dev_nonfinite = (not math.isfinite(xd[i])) or (not math.isfinite(wd[i]))
            if dev_nonfinite:
                oracle += 1
                if math.isfinite(xd[i]):
                    oracle_finite += 1
                    tol = 1e-15 * (1.0 + abs(xs[i]))
                    if abs(xs[i] - xd[i]) <= tol:
                        oracle_node += 1
                continue
            if max(abs(ws[i]), abs(wd[i])) >= 1e-280:
                above += 1
                gap = ulp_gap(ws[i], wd[i])
                if gap > 8.0 and abs(ws[i] - wd[i]) > 1e-15:
                    above_fail += 1
            else:
                below += 1
                if wd[i] == 0.0:
                    below_dev_zero += 1
                elif ulp_gap(ws[i], wd[i]) > 16.0:
                    below_over += 1
    one = math.ulp(1.0)
    print("ulp_of_one %.16e" % one)
    print("eight_ulps_of_one %.16e" % (8.0 * one))
    print("tip_nonfinite_weights %d" % tip_nonfinite)
    print("above %d above_fail %d" % (above, above_fail))
    print("below %d below_over16 %d below_dev_zero %d" % (below, below_over, below_dev_zero))
    print(
        "develop_nonfinite %d finite_develop_node %d finite_develop_node_near_tip %d"
        % (oracle, oracle_finite, oracle_node)
    )
    named = [
        (512, 128.0, 128.0),
        (500, 0.0, 1400.0),
        (1200, -0.37, 400.0),
        (1000, 1000.0, -0.9989),
        (16, 20.0, -0.95),
    ]
    for key in named:
        if key not in tip or key not in dev:
            print("missing %s" % (key,))
            continue
        xs, ws = tip[key]
        xd, wd = dev[key]
        n = key[0]
        print(
            "end n %d x0 %s w0 %s xn %s wn %s"
            % (n, show(xs[0]), show(ws[0]), show(xs[n - 1]), show(ws[n - 1]))
        )
        print(
            "dev n %d x0 %s w0 %s xn %s wn %s"
            % (n, show(xd[0]), show(wd[0]), show(xd[n - 1]), show(wd[n - 1]))
        )
    slots = [(1000, 1000.0, -0.9989, 906), (1000, 1000.0, -0.9989, 909)]
    for n, alpha, beta, slot in slots:
        key = (n, alpha, beta)
        if key not in tip or key not in dev:
            print("missing slot %d" % slot)
            continue
        xs, ws = tip[key]
        xd, wd = dev[key]
        i = slot - 1
        print(
            "slot %d x %.17g w %.17e xulp %.3f"
            % (slot, xs[i], ws[i], ulp_gap(xs[i], xd[i]))
        )
        wulp = ulp_gap(ws[i], wd[i])
        print("slot %d devw %.17e wulp %.3f" % (slot, wd[i], wulp))
    refs = [
        (1000, 1000.0, -0.9989, 906, 3.796424064502589812e-311),
        (1000, 1000.0, -0.9989, 909, 1.204154825205550973e-317),
        (500, 0.0, 1400.0, 1, 2.0432609261285385e-221),
        (500, 0.0, 1400.0, 4, 2.2581320955564203e-192),
    ]
    for n, alpha, beta, slot, ref in refs:
        key = (n, alpha, beta)
        if key not in tip:
            print("missing ref %d %g %g %d" % (n, alpha, beta, slot))
            continue
        w = tip[key][1][slot - 1]
        gap = ulp_gap(w, ref)
        absolute = abs(w - ref)
        print(
            "ref n %d a %g b %g slot %d ulps %.1f abs %.3e"
            % (n, alpha, beta, slot, gap, absolute)
        )
        if key in dev:
            dw = dev[key][1][slot - 1]
            if math.isfinite(dw):
                print(
                    "devref n %d slot %d w %.17e ulps %.1f abs %.3e"
                    % (n, slot, dw, ulp_gap(dw, ref), abs(dw - ref))
                )
            else:
                print("devref n %d slot %d w nonfinite" % (n, slot))
    node_refs = [
        (1000, 1000.0, -0.9989, 906, 0.5075402308824403678),
        (1000, 1000.0, -0.9989, 909, 0.5148526611590482856),
    ]
    for n, alpha, beta, slot, ref in node_refs:
        key = (n, alpha, beta)
        if key not in tip:
            print("missing node %d %g %g %d" % (n, alpha, beta, slot))
            continue
        x = tip[key][0][slot - 1]
        print(
            "noderef n %d a %g b %g slot %d ulps %.1f abs %.3e"
            % (n, alpha, beta, slot, ulp_gap(x, ref), abs(x - ref))
        )


if __name__ == "__main__":
    main()
