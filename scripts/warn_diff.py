"""Count gfortran warnings on two copies of gjp_rec.f90.

The compile line is
gfortran -O2 -fcoarray=single -Wall -Wextra -Wunused-dummy-argument
-fimplicit-none -ffree-form -fsyntax-only
plus one -I directory for the module path.

python3 scripts/warn_diff.py TIP_SRC DEV_SRC INCLUDE_DIR
"""
import subprocess
import sys


def warnings(src, include):
    cmd = [
        "gfortran",
        "-O2",
        "-fcoarray=single",
        "-Wall",
        "-Wextra",
        "-Wunused-dummy-argument",
        "-fimplicit-none",
        "-ffree-form",
        "-fsyntax-only",
        "-I",
        include,
        "-c",
        src,
    ]
    proc = subprocess.run(
        cmd, capture_output=True, text=True, check=False
    )
    text = proc.stderr
    lines = [ln for ln in text.splitlines() if "Warning:" in ln]
    return lines, text


def main():
    tip_lines, tip_text = warnings(sys.argv[1], sys.argv[3])
    dev_lines, dev_text = warnings(sys.argv[2], sys.argv[3])
    print("tip %d" % len(tip_lines))
    print("develop %d" % len(dev_lines))
    print("new %d" % (len(tip_lines) - len(dev_lines)))
    sys.stdout.write(tip_text)


if __name__ == "__main__":
    main()
