"""Classify each dumped row from the dump itself.

A row is non-finite when any node or any weight fails math.isfinite.
A finite row is develop-broken when a stored node misses
abs(x - x_next) <= 1e-15*(1+abs(x)).
x_next is one Newton update from scripts/jacobi_analytic_dps30.py.
The printed newton_step is the size of that update.
On a far stored node the step is not the distance to the indexed root.
A finite row that passes on every node is node-ok.
The flag is that computation. It is not a hand label.

python3 scripts/classify_rows.py dump.bin
"""
import math
import struct
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jacobi_analytic_dps30 import polished_weight


def rows(path):
    data = Path(path).read_bytes()
    off = 0
    while off < len(data):
        n = struct.unpack_from("<i", data, off)[0]
        off += 4
        alpha, beta = struct.unpack_from("<dd", data, off)
        off += 16
        xs = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        ws = struct.unpack_from("<" + "d" * n, data, off)
        off += 8 * n
        yield n, alpha, beta, xs, ws


def node_miss(n, alpha, beta, xs):
    worst = None
    for slot, x in enumerate(xs, 1):
        if not math.isfinite(x):
            return slot, math.inf, 1e-15 * (1.0 + abs(x))
        root, _weight = polished_weight(n, alpha, beta, repr(x))
        err = abs(x - float(root))
        tol = 1e-15 * (1.0 + abs(x))
        if err > tol and (worst is None or err > worst[1]):
            worst = (slot, err, tol)
    return worst


def main():
    n_fin = 0
    n_non = 0
    n_broken = 0
    n_ok = 0
    for n, alpha, beta, xs, ws in rows(sys.argv[1]):
        nodes_ok = all(math.isfinite(v) for v in xs)
        weights_ok = all(math.isfinite(v) for v in ws)
        finite = nodes_ok and weights_ok
        miss = node_miss(n, alpha, beta, xs) if finite else (0, math.inf, 0.0)
        if not finite:
            kind = "non-finite"
            n_non += 1
        elif miss is not None:
            kind = "develop-broken"
            n_fin += 1
            n_broken += 1
        else:
            kind = "node-ok"
            n_fin += 1
            n_ok += 1
        line = "%d %.16g %.16g %s" % (n, alpha, beta, kind)
        if miss is not None and finite:
            slot, err, tol = miss
            line += " worst_slot %d newton_step %.6e tol %.6e" % (slot, err, tol)
        print(line, flush=True)
    print(
        "finite %d non-finite %d develop-broken %d node-ok %d"
        % (n_fin, n_non, n_broken, n_ok)
    )


if __name__ == "__main__":
    main()
