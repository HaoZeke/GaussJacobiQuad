# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Time scale() with the integer exponent checks removed.

The patch deletes the dex, delta, and dextra checks.
scale() then runs on every degree.
The weight call stays as it is in the source.
scripts/paired_medians.py times the patched binary.
The command reads the recurrence source.
The next arguments are a work directory and an include directory.
Pass the two rgsafemath link directories next.
The next argument is the develop timing binary.
The next argument is O2 or O3.
The remaining arguments are object files linked unchanged.
"""
import subprocess
import sys
from pathlib import Path

ROWS = {
    "dex": (
        "            dex = extra - extra_now\n"
        "            if (dex /= 0) then\n"
        "                do jj = 1, nloc\n"
        "                    Pm1c(jj) = scale(Pm1c(jj), -dex)\n"
        "                    Pc(jj) = scale(Pc(jj), -dex)\n"
        "                    scv(jj) = scv(jj) + dex\n"
        "                end do\n"
        "                extra_now = extra\n"
        "            end if\n",
        "            dex = extra - extra_now\n"
        "            do jj = 1, nloc\n"
        "                Pm1c(jj) = scale(Pm1c(jj), -dex)\n"
        "                Pc(jj) = scale(Pc(jj), -dex)\n"
        "                scv(jj) = scv(jj) + dex\n"
        "            end do\n"
        "            extra_now = extra\n",
    ),
    "delta": (
        "                delta = base + extra - scv(jj)\n"
        "                if (delta /= 0) then\n"
        "                    Pm1c(jj) = scale(Pm1c(jj), -delta)\n"
        "                    Pc(jj) = scale(Pc(jj), -delta)\n"
        "                    scv(jj) = base + extra\n"
        "                end if\n",
        "                delta = base + extra - scv(jj)\n"
        "                Pm1c(jj) = scale(Pm1c(jj), -delta)\n"
        "                Pc(jj) = scale(Pc(jj), -delta)\n"
        "                scv(jj) = base + extra\n",
    ),
    "dextra": (
        "            dextra = rec_deriv_extra(npts, xj, alpha, beta)\n"
        "            if (dextra /= 0) then\n"
        "                Pm1c(jj) = scale(Pm1c(jj), -dextra)\n"
        "                Pc(jj) = scale(Pc(jj), -dextra)\n"
        "            end if\n",
        "            dextra = rec_deriv_extra(npts, xj, alpha, beta)\n"
        "            Pm1c(jj) = scale(Pm1c(jj), -dextra)\n"
        "            Pc(jj) = scale(Pc(jj), -dextra)\n",
    ),
}


def run(cmd):
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise SystemExit(proc.returncode)


def main():
    src = Path(sys.argv[1])
    work = Path(sys.argv[2])
    inc = sys.argv[3]
    lib1 = sys.argv[4]
    lib2 = sys.argv[5]
    dev_med = sys.argv[6]
    opt = sys.argv[7]
    objs = sys.argv[8:]
    if opt not in ("O2", "O3"):
        raise SystemExit("opt is O2 or O3")
    text = src.read_text()
    for name, (old, new) in ROWS.items():
        count = text.count(old)
        if count != 1:
            raise SystemExit("%s count %d" % (name, count))
        text = text.replace(old, new, 1)
    if text.count("call gjp_jacobi_weights(npts, alpha, beta, x, wts)") != 2:
        raise SystemExit("the weight call changed")
    work.mkdir(parents=True, exist_ok=True)
    mod = work / "mod"
    mod.mkdir(exist_ok=True)
    (work / "gjp_rec.f90").write_text(text)
    flags = ["-" + opt, "-fcoarray=single"]
    run(["gfortran", *flags, "-I", inc, "-J", str(mod), "-c", str(work / "gjp_rec.f90"), "-o", str(work / "gjp_rec.o")])
    driver = Path(__file__).with_name("time_med.f90")
    run(["gfortran", *flags, "-I", inc, "-I", str(mod), "-c", str(driver), "-o", str(work / "time_med.o")])
    run(
        [
            "gfortran",
            *flags,
            str(work / "time_med.o"),
            str(work / "gjp_rec.o"),
            *objs,
            "-L",
            lib1,
            "-lrgsafemath_f90",
            "-L",
            lib2,
            "-lrgsafemath",
            "-o",
            str(work / "med"),
        ]
    )
    run(
        [
            sys.executable,
            str(Path(__file__).with_name("paired_medians.py")),
            str(work / "med"),
            dev_med,
            opt + "-uncond",
        ]
    )


if __name__ == "__main__":
    main()
