#!/usr/bin/env python3
# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Write a module and every module it uses into one file under dist/.

Modules that are not in src/, such as rgsafemath, are printed. The exported file
needs them when it is compiled.
"""
# Cannot use ! in statements with this if strip-comments is true

import argparse
import re
from pathlib import Path

import add_headers

ROOT = Path(__file__).resolve().parents[1]
USE = re.compile(r"^\s*use\b(?:\s*,\s*intrinsic)?(?:\s*::)?\s*(\w+)", re.I | re.M)


def files_in_order(modulename):
    """Files of the module and of those it uses, each after the ones it needs.

    A module is in the file of its name. Returns the files and the names of the
    modules that have none.
    """
    files, external = [], []

    def visit(name):
        path = ROOT / "src" / f"{name}.f90"
        if path in files or name in external:
            return
        if not path.is_file():
            external.append(name)
            return
        for used in USE.findall(path.read_text()):
            visit(used)
        files.append(path)

    visit(modulename)
    return files, external


def process_files(fname, strip_comments=True):
    with open(fname, "r") as f:
        content = f.read()
    # Remove everything between ! BEGIN_HEADER and ! END_HEADER
    content = re.sub(r"! BEGIN_HEADER.*?! END_HEADER\n", "", content, flags=re.DOTALL)
    # Optionally, remove lines starting with !
    if strip_comments:
        content = re.sub(r"(!.*?$)|(\s*!.*?$)", "", content, flags=re.MULTILINE)
    return content


def export_single(modulename, strip_comments=True, outname=None):
    if outname is None:
        outname = f"{modulename}_single.f90"

    files, external = files_in_order(modulename)
    if not files:
        raise SystemExit(f"src/ has no module {modulename}")
    print(f"Concatenating {[f.name for f in files]}")
    print(f"Modules from elsewhere: {external}")

    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    with (dist / outname).open("w") as f_out:
        f_out.write("".join(process_files(f, strip_comments) for f in files))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export single file algorithms.")
    parser.add_argument(
        "--modulename", type=str, required=True, help="Module to export"
    )
    parser.add_argument(
        "--outname", type=str, required=False, help="Defaults to modulename_single.f90"
    )
    parser.add_argument(
        "--strip-comments",
        dest="strip_comments",
        action="store_true",
        help="Remove comments",
    )
    parser.add_argument(
        "--keep-comments",
        dest="strip_comments",
        action="store_false",
        help="Keep comments",
    )
    parser.set_defaults(strip_comments=True)

    args = parser.parse_args()
    export_single(args.modulename, args.strip_comments, args.outname)
    add_headers.add_headers([ROOT / "dist"], ["f90"])
