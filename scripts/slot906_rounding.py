# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Stored weight on slot 906 against the dps=30 reference.

The row is n=1000, alpha=1000, beta=-0.9989.
The source is compiled as it stands.
The reference weight is one Newton step at dps=30.
The last argument is a develop dump that contains the row.
The command reads the recurrence source.
The next arguments are a work directory and an include directory.
Pass the two rgsafemath link directories next.
The remaining arguments before the dump are object files.
"""
import math
import struct
import subprocess
import sys
from pathlib import Path

FLAGS = ["-O2", "-fcoarray=single"]

DRIVER = """program slot906_row
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer, parameter :: n = 1000
    real(dp), parameter :: alpha = 1000.0_dp
    real(dp), parameter :: beta = -0.9989_dp
    real(dp) :: x(n), w(n)
    call gauss_jacobi_rec(n, alpha, beta, x, w)
    print '(A,1P,E26.17E3)', 'S906 apiw ', w(906)
    print '(A,1P,E26.17E3)', 'S906 apix ', x(906)
end program slot906_row
"""


def run(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(proc.returncode)
    return proc


def load_slot(path):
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
        if n == 1000 and alpha == 1000.0 and beta == -0.9989:
            return xs[905], ws[905]
    raise SystemExit("develop dump has no slot 906 row")


def grab(text, key):
    for line in text.splitlines():
        if line.startswith(key):
            return float(line.split()[-1])
    raise SystemExit("missing " + key)


def main():
    src = Path(sys.argv[1])
    work = Path(sys.argv[2])
    inc = sys.argv[3]
    lib1 = sys.argv[4]
    lib2 = sys.argv[5]
    devbin = sys.argv[6]
    objs = sys.argv[7:]
    work.mkdir(parents=True, exist_ok=True)
    mod = work / "mod"
    mod.mkdir(exist_ok=True)
    (work / "gjp_rec.f90").write_text(src.read_text())
    (work / "slot906_row.f90").write_text(DRIVER)
    run(
        [
            "gfortran",
            *FLAGS,
            "-I",
            inc,
            "-J",
            str(mod),
            "-c",
            str(work / "gjp_rec.f90"),
            "-o",
            str(work / "gjp_rec.o"),
        ]
    )
    run(
        [
            "gfortran",
            *FLAGS,
            "-I",
            str(mod),
            "-I",
            inc,
            "-c",
            str(work / "slot906_row.f90"),
            "-o",
            str(work / "slot906_row.o"),
        ]
    )
    run(
        [
            "gfortran",
            *FLAGS,
            str(work / "slot906_row.o"),
            str(work / "gjp_rec.o"),
            *objs,
            "-L",
            lib1,
            "-lrgsafemath_f90",
            "-L",
            lib2,
            "-lrgsafemath",
            "-o",
            str(work / "slot906_row"),
        ]
    )
    proc = run([str(work / "slot906_row")])
    api_w = grab(proc.stdout, "S906 apiw")
    x = grab(proc.stdout, "S906 apix")
    dev_x, dev_w = load_slot(devbin)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from jacobi_analytic_dps30 import polished_weight

    root, weight = polished_weight(1000, "1000", "-0.9989", repr(x))
    ref = float(weight)
    tip_ulps = abs(api_w - ref) / math.ulp(ref)
    if dev_w == 0.0:
        dev_ulps = math.inf
    else:
        dev_ulps = abs(dev_w - ref) / math.ulp(ref)
    dev_show = "0" if dev_w == 0.0 else "%.17e" % dev_w
    print("slot 906 n 1000 alpha 1000 beta -0.9989")
    print("develop_weight %s" % dev_show)
    print("tip_weight %.17e" % api_w)
    print("reference_weight %.17e" % ref)
    print("tip_ulps %.3f" % tip_ulps)
    print("develop_ulps %.3f" % dev_ulps)
    print("develop_node %.17e tip_node %.17e" % (dev_x, x))
    print("dps30_root %.20f" % float(root))
    print("dps30_weight %.20e" % ref)
    if tip_ulps <= 16.0:
        print("The stored weight is within 16 ulps.")
    else:
        print("The stored weight misses 16 ulps.")
    if api_w == dev_w:
        print("The stored weight matches develop.")
    elif dev_w == 0.0:
        print("develop stores 0 for this weight.")


if __name__ == "__main__":
    main()
