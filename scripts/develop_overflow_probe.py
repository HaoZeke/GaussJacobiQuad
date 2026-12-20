# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Probe whether the recurrence still misses the overflowed nodes.

The command reads a source tree.
The next arguments are an include directory and two rgsafemath directories.
Three rows are the ones whose three-term sum overflows.
The reference root is one Newton step at dps=30.
A miss is farther than 1e-15*(1+abs(x)).
"""
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jacobi_analytic_dps30 import polished_weight

FLAGS = ["-O2", "-fcoarray=single"]
ROWS = (
    (1000, "-0.9504", "500", 0),
    (2048, "-0.9504", "500", 0),
    (2048, "500", "-0.9504", -1),
)


def run(cmd, **kwargs):
    proc = subprocess.run(cmd, check=False, **kwargs)
    if proc.returncode != 0:
        if proc.stderr:
            sys.stderr.write(proc.stderr)
        raise SystemExit(proc.returncode)
    return proc


def main():
    src = Path(sys.argv[1])
    inc = sys.argv[2]
    lib1 = sys.argv[3]
    lib2 = sys.argv[4]
    work = Path(sys.argv[5])
    work.mkdir(parents=True, exist_ok=True)
    mod = work / "mod"
    mod.mkdir(exist_ok=True)
    units = ["gjp_types.f90", "gjp_constants.f90", "gjp_common.f90", "gjp_rec.f90"]
    objs = []
    for name in units:
        obj = work / (Path(name).stem + ".o")
        run(
            [
                "gfortran",
                *FLAGS,
                "-I",
                str(mod),
                "-I",
                inc,
                "-J",
                str(mod),
                "-c",
                str(src / "src" / name),
                "-o",
                str(obj),
            ]
        )
        objs.append(str(obj))
    driver = Path(__file__).with_name("develop_overflow_probe.f90")
    run(
        [
            "gfortran",
            *FLAGS,
            "-I",
            str(mod),
            "-I",
            inc,
            "-c",
            str(driver),
            "-o",
            str(work / "probe.o"),
        ]
    )
    binary = work / "probe"
    run(
        [
            "gfortran",
            *FLAGS,
            str(work / "probe.o"),
            *objs,
            "-L",
            lib1,
            "-lrgsafemath_f90",
            "-L",
            lib2,
            "-lrgsafemath",
            "-o",
            str(binary),
        ]
    )
    text = "".join("%d %s %s\n" % (n, a, b) for n, a, b, _side in ROWS)
    proc = run([str(binary)], input=text, capture_output=True, text=True)
    sys.stdout.write(proc.stdout)
    misses = 0
    lines = [line for line in proc.stdout.splitlines() if line.startswith("ROW")]
    if len(lines) != len(ROWS):
        raise SystemExit("probe row count %d" % len(lines))
    for line, (n, alpha, beta, side) in zip(lines, ROWS):
        bits = line.split()
        x1 = float(bits[7])
        xn = float(bits[8])
        got = xn if side < 0 else x1
        root, _weight = polished_weight(n, alpha, beta, repr(got))
        root_f = float(root)
        err = abs(got - root_f)
        tol = 1e-15 * (1.0 + abs(got))
        if err > tol or int(bits[4]) or int(bits[5]) or int(bits[6]):
            misses += 1
            mark = "MISS"
        else:
            mark = "NEAR"
        print(
            "%s n %d alpha %s beta %s err %.6e tol %.6e"
            % (mark, n, alpha, beta, err, tol)
        )
    print("problem_rows %d" % misses)


if __name__ == "__main__":
    main()
