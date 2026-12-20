# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Count differing bytes between stream dumps.

The first argument is the tip commit.
Each following triple is a label, a left path, and a right path.
IDENTICAL means the files have the same bytes.
DIFF prints the number of bytes that differ.
The size is the left file's length.

python3 scripts/stream_bytes.py TIP LABEL LEFT RIGHT ...
"""
import sys


def diff_bytes(left, right):
    n = 0
    size = 0
    with open(left, "rb") as fa, open(right, "rb") as fb:
        while True:
            ba = fa.read(1 << 20)
            bb = fb.read(1 << 20)
            if not ba and not bb:
                break
            if len(ba) != len(bb):
                return size + max(len(ba), len(bb)), None
            size += len(ba)
            if ba != bb:
                n += sum(x != y for x, y in zip(ba, bb))
    return size, n


def main():
    if len(sys.argv) < 5 or (len(sys.argv) - 2) % 3 != 0:
        raise SystemExit("usage: stream_bytes.py TIP LABEL LEFT RIGHT ...")
    print("tip %s" % sys.argv[1])
    args = sys.argv[2:]
    for i in range(0, len(args), 3):
        label, left, right = args[i : i + 3]
        size, n = diff_bytes(left, right)
        if n is None:
            print("%s SIZE_MISMATCH size %d" % (label, size))
        elif n == 0:
            print("%s IDENTICAL diff_bytes 0 size %d" % (label, size))
        else:
            print("%s DIFF diff_bytes %d size %d" % (label, n, size))


if __name__ == "__main__":
    main()
