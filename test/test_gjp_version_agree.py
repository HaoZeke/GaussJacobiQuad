# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Checked-in versions across the release files.

fpm stores the release triple. tbump.toml current stores that same
triple, because its regex is major.minor.patch. Meson, towncrier,
pyproject, and the Python version strings store the PEP 440 text. The
gauss-jacobi-quad crate stores the SemVer spelling of that text.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import parse_gjp_version as parser  # noqa: E402


def quoted_version(path: Path, pattern: str) -> str:
    match = re.search(pattern, path.read_text())
    if not match:
        raise SystemExit(f"no version in {path}")
    return match.group(1)


def main() -> int:
    source = ROOT / "src" / "gjp_version.f90"
    if not source.is_file():
        raise SystemExit(f"missing {source}")
    fpm_version = quoted_version(ROOT / "fpm.toml", r'(?m)^version\s*=\s*"([^"]+)"')
    meson_version = quoted_version(ROOT / "meson.build", r"version:\s*'([^']+)'")
    town_version = quoted_version(
        ROOT / "towncrier.toml", r'(?m)^version\s*=\s*"([^"]+)"'
    )
    major, minor, patch, text = parser.fortran_constants(source)
    fpm_parts = parser.parse_version(fpm_version)
    meson_parts = parser.parse_version(meson_version)
    town_parts = parser.parse_version(town_version)
    triple = f"{major}.{minor}.{patch}"
    if (
        fpm_parts != (major, minor, patch)
        or meson_parts != (major, minor, patch)
        or town_parts != (major, minor, patch)
    ):
        raise SystemExit(
            f"components fpm {fpm_parts} meson {meson_parts} "
            f"towncrier {town_parts} module {(major, minor, patch)}"
        )
    # fpm rejects pre-release text, so fpm.toml stores only the release triple.
    if fpm_version != triple:
        raise SystemExit(f"fpm.toml {fpm_version!r} != release triple {triple}")
    tbump = quoted_version(ROOT / "tbump.toml", r'(?m)^current = "([^"]+)"')
    if tbump != triple:
        raise SystemExit(f"tbump.toml current {tbump!r} != release triple {triple}")
    if text != meson_version:
        raise SystemExit(f"{source} string {text!r} != meson {meson_version!r}")
    # towncrier build without --version uses this string, suffix included.
    if town_version != meson_version:
        raise SystemExit(f"towncrier.toml {town_version!r} != meson {meson_version!r}")
    pyproject = quoted_version(ROOT / "pyproject.toml", r'(?m)^version\s*=\s*"([^"]+)"')
    if pyproject != meson_version:
        raise SystemExit(f"pyproject.toml {pyproject!r} != meson {meson_version!r}")
    cargo_version = parser.semver_version(meson_version)
    cargo = quoted_version(
        ROOT / "crates" / "gauss-jacobi-quad" / "Cargo.toml",
        r'(?m)^version\s*=\s*"([^"]+)"',
    )
    if cargo != cargo_version:
        raise SystemExit(
            f"Cargo.toml {cargo!r} != SemVer {cargo_version!r} of {meson_version!r}"
        )
    lock = quoted_version(
        ROOT / "Cargo.lock",
        r'name = "gauss-jacobi-quad"\nversion = "([^"]+)"',
    )
    if lock != cargo_version:
        raise SystemExit(
            f"Cargo.lock gauss-jacobi-quad {lock!r} != SemVer {cargo_version!r}"
        )
    python_files = (
        (
            ROOT / "python" / "src" / "gauss_jacobi_quad" / "_core.c",
            r'PyModule_AddStringConstant\(module, "__version__", "([^"]+)"\)',
        ),
        (
            ROOT / "python" / "src" / "gauss_jacobi_quad" / "__init__.py",
            r'__version__ = getattr\(_core, "__version__", "([^"]+)"\)',
        ),
        (
            ROOT / "interfaces" / "PyInterface" / "gauss_jacobi_quad.py",
            r'(?m)^__version__\s*=\s*"([^"]+)"',
        ),
        (
            ROOT / "python" / "tests" / "test_package.py",
            r'assert __version__ == "([^"]+)"',
        ),
    )
    for path, pattern in python_files:
        got = quoted_version(path, pattern)
        if got != meson_version:
            raise SystemExit(f"{path} {got!r} != meson {meson_version!r}")
    print(
        f"agree fpm {fpm_version} meson {meson_version} "
        f"towncrier {town_version} pyproject {pyproject} "
        f"cargo {cargo} tbump {tbump} -> {triple}"
    )
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except parser.VersionError as exc:
        sys.stderr.write(f"error: {exc}\n")
        sys.exit(1)
