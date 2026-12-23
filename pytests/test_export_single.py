# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""scripts/export_single.py, which puts a kernel into one file for vendoring."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import export_single  # noqa: E402

# P_2^(1,1) has the zeros -+1/sqrt(5) and the weights 2/3.
PROGRAM = """
program one_rule
use gjp_gst, only: gauss_jacobi_gst
use gjp_types, only: dp
implicit none
real(dp) :: x(2), w(2)
call gauss_jacobi_gst(2, 1.0_dp, 1.0_dp, x, w)
if (any(abs(x - [-1.0_dp, 1.0_dp] / sqrt(5.0_dp)) > epsilon(x))) error stop "nodes"
if (any(abs(w - 2.0_dp / 3.0_dp) > epsilon(w))) error stop "weights"
end program one_rule
"""


@pytest.mark.parametrize("module", ["gjp_gst", "gjp_gw", "gjp_algo665", "gjp_ends"])
def test_a_module_follows_those_it_uses(module):
    files, external = export_single.files_in_order(module)
    assert files[-1].name == f"{module}.f90"
    assert set(external) <= {"rgsafemath", "iso_c_binding", "ieee_arithmetic"}
    known = set(external)
    for f in files:
        used = re.findall(r"^\s*use\W+(?:intrinsic\W+)?(\w+)", f.read_text(), re.M)
        assert set(used) <= known, f.name
        known.add(f.stem)


@pytest.mark.parametrize("strip", [True, False])
def test_gst_compiles_on_its_own(tmp_path, strip):
    out = tmp_path / "gst.f90"
    export_single.export_single("gjp_gst", strip, out)
    main = tmp_path / "main.f90"
    main.write_text(PROGRAM)
    fc = os.environ.get("FC", "gfortran")
    exe = tmp_path / "rule"
    cmd = [fc, "-fcoarray=single", "-J", tmp_path, "-o", exe, out, main]
    subprocess.run([str(c) for c in cmd], check=True)
    subprocess.run([str(exe)], check=True)
