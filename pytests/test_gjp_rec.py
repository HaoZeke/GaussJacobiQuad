# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def extract_values(output_str):
    lines = output_str.strip().split("\n")
    roots = []
    weights = []
    for line in lines:
        # CLI prints "Root: ... Weight: ..." (and may include fpm build noise)
        if "Root:" not in line or "Weight:" not in line:
            continue
        parts = line.split()
        # Root: [sign] value Weight: value
        try:
            ri = parts.index("Root:")
            wi = parts.index("Weight:")
            root = float(parts[ri + 1])
            weight = float(parts[wi + 1])
        except (ValueError, IndexError):
            continue
        roots.append(root)
        weights.append(weight)
    if not roots:
        raise ValueError(f"no Root/Weight lines in output:\n{output_str[-2000:]}")
    return np.array(roots), np.array(weights)


def _rgsafemath_fpm_args():
    """Return (--flag, --link-flag) additions for Meson-built rgsafemath if present."""
    fflags = ["-fcoarray=single"]
    ldflags = []
    rg_root = ROOT / "bbdir" / "subprojects" / "rgsafemath"
    if rg_root.is_dir():
        mod = next((rg_root / "fortran").rglob("rgsafemath.mod"), None)
        if mod is not None:
            fflags.append(f"-I{mod.parent}")
        f90_dir = rg_root / "fortran"
        if (f90_dir / "librgsafemath_f90.a").is_file():
            ldflags.append(f"-L{f90_dir}")
        if (rg_root / "librgsafemath.a").is_file():
            ldflags.append(f"-L{rg_root}")
    extra_f = os.environ.get("FPM_FFLAGS", "").strip()
    extra_l = os.environ.get("FPM_LDFLAGS", "").strip()
    if extra_f:
        fflags.append(extra_f)
    if extra_l:
        ldflags.append(extra_l)
    args = ["--flag", " ".join(fflags)]
    if ldflags:
        args.extend(["--link-flag", " ".join(ldflags)])
    return args


def run_fortran(n, alpha, beta, method):
    cmd = [
        "fpm",
        "run",
        "gjp_quad",
        *_rgsafemath_fpm_args(),
        "--",
        str(n),
        "{:.1f}".format(alpha),
        "{:.1f}".format(beta),
        method,
    ]
    result = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    out = result.stdout.decode()
    if result.returncode != 0:
        raise RuntimeError(f"fpm run failed ({result.returncode}):\n{out[-3000:]}")
    return extract_values(out)


def run_python(n, alpha, beta):
    result = subprocess.run(
        [
            sys.executable,
            "scripts/sympy_gauss_jac.py",
            "--npts",
            str(n),
            "--alpha",
            str(alpha),
            "--beta",
            str(beta),
        ],
        stdout=subprocess.PIPE,
    )
    return extract_values(result.stdout.decode())


@pytest.mark.parametrize(
    "n, alpha, beta, method",
    [
        (3, 1, 5, "rec"),
        (5, 2, 3, "rec"),
        pytest.param(
            10,
            0.0,
            30.0,
            "rec",
            marks=pytest.mark.xfail(reason="High beta values diverge"),
        ),
        (3, 1, 5, "gw"),
        (5, 2, 3, "gw"),
        pytest.param(
            10,
            0.0,
            30.0,
            "gw",
        ),
    ],
)
def test_gjp_quad_rec(n, alpha, beta, method):
    fortran_roots, fortran_weights = run_fortran(n, alpha, beta, method)
    python_roots, python_weights = run_python(n, alpha, beta)

    assert np.allclose(fortran_roots, python_roots, atol=1e-14)
    assert np.allclose(fortran_weights, python_weights, atol=1e-14)
