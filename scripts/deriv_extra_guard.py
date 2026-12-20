# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Count the else arm inside rec_deriv_extra.

The row is n=1000, alpha=-0.9504, beta=500.
A scratch copy of the module drops pure and counts that arm.
The row runs through gauss_jacobi_rec.
The command reads the recurrence source.
The next arguments are a work directory and an include directory.
Pass the two rgsafemath link directories next.
The remaining arguments are object files linked unchanged.
"""
import subprocess
import sys
from pathlib import Path

FLAGS = ["-O2", "-fcoarray=single"]

NEEDLE = """    if (bound > 0.0_dp) then
        e = exponent(bound)
    else
        e = 0
    end if
"""

INSERT = """    if (bound > 0.0_dp) then
        e = exponent(bound)
    else
        e = 0
        rec_else_hits = rec_else_hits + 1
    end if
"""

ANCHOR = "integer, parameter :: scale_guard = 1 + 1\n"
COUNTER = ANCHOR + "integer :: rec_else_hits = 0\n"

PRINT_OLD = (
    "    call gjp_jacobi_weights(npts, alpha, beta, x, wts)\n"
    "    deallocate (ders)\n"
)
PRINT_HIT = (
    "    call gjp_jacobi_weights(npts, alpha, beta, x, wts)\n"
    "    print '(A,I0)', 'else_arm ', rec_else_hits\n"
    "    deallocate (ders)\n"
)

DRIVER = """program deriv_extra_row
    use gjp_types, only: dp
    use gjp_rec, only: gauss_jacobi_rec
    implicit none
    integer, parameter :: n = 1000
    real(dp), parameter :: alpha = -0.9504_dp
    real(dp), parameter :: beta = 500.0_dp
    real(dp) :: x(n), w(n)
    call gauss_jacobi_rec(n, alpha, beta, x, w)
end program deriv_extra_row
"""


def run(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(proc.returncode)
    return proc


def main():
    src = Path(sys.argv[1])
    work = Path(sys.argv[2])
    inc = sys.argv[3]
    lib1 = sys.argv[4]
    lib2 = sys.argv[5]
    objs = sys.argv[6:]
    work.mkdir(parents=True, exist_ok=True)
    mod = work / "mod"
    mod.mkdir(exist_ok=True)
    text = src.read_text()
    if text.count(NEEDLE) != 1:
        raise SystemExit("rec_deriv_extra else arm is not unique")
    if text.count(ANCHOR) != 1:
        raise SystemExit("scale_guard is not unique")
    text = text.replace("\npure ", "\n")
    text = text.replace("    pure ", "    ")
    text = text.replace(ANCHOR, COUNTER, 1)
    text = text.replace(NEEDLE, INSERT, 1)
    if text.count(PRINT_OLD) != 1:
        raise SystemExit("the weight tail is not unique")
    text = text.replace(PRINT_OLD, PRINT_HIT, 1)
    (work / "gjp_rec.f90").write_text(text)
    (work / "deriv_extra_row.f90").write_text(DRIVER)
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
            str(work / "deriv_extra_row.f90"),
            "-o",
            str(work / "deriv_extra_row.o"),
        ]
    )
    run(
        [
            "gfortran",
            *FLAGS,
            str(work / "deriv_extra_row.o"),
            str(work / "gjp_rec.o"),
            *objs,
            "-L",
            lib1,
            "-lrgsafemath_f90",
            "-L",
            lib2,
            "-lrgsafemath",
            "-o",
            str(work / "deriv_extra_row"),
        ]
    )
    print("row n 1000 alpha -0.9504 beta 500")
    proc = run([str(work / "deriv_extra_row")])
    sys.stdout.write(proc.stdout)
    if "else_arm 0" in proc.stdout:
        raise SystemExit("rec_deriv_extra else arm was not entered")


if __name__ == "__main__":
    main()
