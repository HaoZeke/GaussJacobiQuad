"""Median of 61 interleaved pairs for gauss_jacobi_rec.

scripts/time_med.f90 is compiled with
gfortran -O2 -fcoarray=single
or with
gfortran -O3 -fcoarray=single
and linked with the same flags.
Each run of that driver prints the median of 21 calls
after 5 warm-up calls.
This script runs 61 pairs.
A pair is the tip binary, then the develop binary.
Both run under taskset -c 3.
OMP_NUM_THREADS is 1. OPENBLAS_NUM_THREADS is 1.
LD_LIBRARY_PATH is unset.

python3 scripts/paired_medians.py TIP DEV TAG
"""
import os
import statistics
import subprocess
import sys

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ.pop("LD_LIBRARY_PATH", None)
ENV = os.environ.copy()

ROWS = [
    ("plain16", ["16", "20", "-0.95"]),
    ("plain256", ["256", "20", "0.5"]),
    ("fire256a", ["256", "500", "-0.999"]),
    ("fire256b", ["256", "20", "-0.9999"]),
    ("fire1000", ["1000", "-0.9504", "500"]),
    ("fire2048", ["2048", "2", "-0.999"]),
    ("nan2048", ["2048", "-0.9504", "500"]),
    ("nan2048swap", ["2048", "500", "-0.9504"]),
]


def one(binary, args):
    proc = subprocess.run(
        ["taskset", "-c", "3", binary, *args],
        capture_output=True,
        text=True,
        env=ENV,
        check=False,
    )
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(proc.returncode)
    return float(proc.stdout.split()[0])


def main():
    tip = sys.argv[1]
    dev = sys.argv[2]
    tag = sys.argv[3]
    for name, args in ROWS:
        ratios = []
        for i in range(61):
            ratios.append(one(tip, args) / one(dev, args))
            if (i + 1) % 10 == 0:
                med = statistics.median(ratios)
                print(
                    "%s %s partial %d med %.6f" % (tag, name, i + 1, med),
                    flush=True,
                )
        quarters = statistics.quantiles(
            ratios, n=4, method="inclusive"
        )
        q1 = quarters[0]
        q3 = quarters[2]
        med = statistics.median(ratios)
        lo = min(ratios)
        hi = max(ratios)
        print(
            "%s %s n %d med %.6f q1 %.6f q3 %.6f min %.6f max %.6f"
            % (tag, name, len(ratios), med, q1, q3, lo, hi),
            flush=True,
        )


if __name__ == "__main__":
    main()
