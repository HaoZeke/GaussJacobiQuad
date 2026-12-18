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
"""Split a project version into major, minor, and patch.

The compact integer matches tblite: 10000 * major + 100 * minor + patch.
Each component must be in 0..99. A larger component collides
(1.100.0 == 2.0.0, 1.2.100 == 1.3.0).

A hyphen or plus suffix is SemVer pre-release or build metadata. A dotted
or glued dev/post/rc tail (1.2.0.dev1, 1.2.0rc.1) is the same release triple.
A fourth numeric component and junk in the last component are rejected.
"""

from __future__ import annotations

import re
import sys
from datetime import datetime, timezone
from pathlib import Path

# Longest tags first so "preview" is not parsed as "pre".
_TAIL = re.compile(
    r"(?i)(?:[._]?(?:alpha|beta|preview|pre|post|rev|rc|dev|a|b|c|r)[._]?\d*)+$"
)
_META = re.compile(r"^[0-9A-Za-z.-]+$")
_ROOT = Path(__file__).resolve().parents[1]


class VersionError(ValueError):
    """The version cannot be packed into GJP_VERSION."""


def parse_version(version: str) -> tuple[int, int, int]:
    text = version.strip()
    if not text:
        raise VersionError("empty version")
    core, _meta = _split_meta(text)
    parts = core.split(".")
    if not 1 <= len(parts) <= 3:
        raise VersionError(f"{version!r} has more than 3 numeric components")
    nums: list[int] = []
    for part in parts:
        if not part.isdigit():
            raise VersionError(f"component {part!r} in {version!r} is not an integer")
        nums.append(int(part))
    while len(nums) < 3:
        nums.append(0)
    major, minor, patch = nums
    for name, value in (("major", major), ("minor", minor), ("patch", patch)):
        if value > 99:
            raise VersionError(
                f"{name} {value} in {version!r} exceeds 99; "
                "GJP_VERSION = 10000*major + 100*minor + patch collides past 99"
            )
    return major, minor, patch


def _split_meta(text: str) -> tuple[str, str]:
    core = text
    meta = ""
    if "+" in core:
        core, meta = core.split("+", 1)
        if not meta or _META.fullmatch(meta) is None:
            raise VersionError(f"bad build metadata in {text!r}")
    if "-" in core:
        core, pre = core.split("-", 1)
        if not pre or _META.fullmatch(pre) is None:
            raise VersionError(f"bad pre-release in {text!r}")
    else:
        stripped = _TAIL.sub("", core)
        if stripped != core:
            if not stripped or stripped.endswith("."):
                raise VersionError(f"bad pre-release tail in {text!r}")
            core = stripped
    if not core:
        raise VersionError(f"no numeric version in {text!r}")
    return core, meta


def fortran_constants(path: Path) -> tuple[int, int, int, str]:
    text = path.read_text()

    def grab(name: str) -> int:
        match = re.search(rf"gjp_version_{name}\s*=\s*(\d+)", text)
        if not match:
            raise VersionError(f"missing gjp_version_{name} in {path}")
        return int(match.group(1))

    string_match = re.search(r'gjp_version_string\s*=\s*"([^"]*)"', text)
    if not string_match:
        raise VersionError(f"missing gjp_version_string in {path}")
    return grab("major"), grab("minor"), grab("patch"), string_match.group(1)


def _replace_one(text: str, pattern: str, repl: str, path: Path) -> str:
    new, count = re.subn(pattern, lambda _match: repl, text, count=1, flags=re.M)
    if count != 1:
        raise VersionError(f"{path}: pattern did not match once")
    return new


_PEP440_CHANNEL = re.compile(
    r"^(?P<release>\d+\.\d+\.\d+)"
    r"(?:(?P<tag>a|b|rc)(?P<num>\d+)|\.dev(?P<dev>\d+))$",
    re.IGNORECASE,
)
_DOTTED_CHANNEL = re.compile(
    r"^(?P<release>\d+\.\d+\.\d+)(?P<tag>a|b|rc)\.(?P<num>\d+)$",
    re.IGNORECASE,
)
# Cargo accepts this subset. A PEP 440 tail outside the mapping fails it.
_CARGO_SEMVER = re.compile(
    r"^(0|[1-9]\d*)(?:\.(0|[1-9]\d*)){1,2}"
    r"(?:-((?:0|[1-9]\d*|[0-9A-Za-z-]*[A-Za-z-][0-9A-Za-z-]*)"
    r"(?:\.(?:0|[1-9]\d*|[0-9A-Za-z-]*[A-Za-z-][0-9A-Za-z-]*))*))?"
    r"(?:\+[0-9A-Za-z-]+(?:\.[0-9A-Za-z-]+)*)?$"
)


def pep440_version(version: str) -> str:
    """Glue a dotted channel number: 1.2.0rc.1 becomes 1.2.0rc1.

    1.2.0.dev1 and a plain X.Y.Z stay the same text.
    """
    match = _DOTTED_CHANNEL.fullmatch(version)
    if match is None:
        return version
    return f"{match.group('release')}{match.group('tag').lower()}{match.group('num')}"


def semver_version(version: str) -> str:
    """Return the SemVer spelling of a PEP 440 pre-release.

    1.2.0a2, 1.2.0b3, 1.2.0rc1, 1.2.0rc.1, and 1.2.0.dev1 become
    1.2.0-alpha.2, 1.2.0-beta.3, 1.2.0-rc.1, 1.2.0-rc.1, and 1.2.0-dev.1.
    A plain X.Y.Z stays the same text.
    """
    version = pep440_version(version)
    match = _PEP440_CHANNEL.fullmatch(version)
    if match is None:
        return version
    release = match.group("release")
    dev = match.group("dev")
    if dev is not None:
        return f"{release}-dev.{dev}"
    name = {"a": "alpha", "b": "beta", "rc": "rc"}[match.group("tag").lower()]
    return f"{release}-{name}.{match.group('num')}"


def spell_versions(version: str) -> tuple[str, str]:
    """Return PEP 440 text and the Cargo SemVer spelling.

    Raises VersionError for a spelling outside Cargo SemVer. Callers
    do this before they write.
    """
    pep440 = pep440_version(version)
    semver = semver_version(version)
    if _CARGO_SEMVER.fullmatch(semver) is None:
        raise VersionError(f"{version} has no SemVer spelling for the Cargo files")
    return pep440, semver


def _replace_named_lock(text: str, version: str, path: Path) -> str:
    """Rewrite the gauss-jacobi-quad package entry in Cargo.lock."""
    pattern = r'^\[\[package\]\]\nname = "gauss-jacobi-quad"\nversion = "[^"]*"'
    repl = f'[[package]]\nname = "gauss-jacobi-quad"\nversion = "{version}"'
    return _replace_one(text, pattern, repl, path)


def apply_version(version: str, root: Path | None = None) -> tuple[int, int, int]:
    """Rewrite release files.

    fpm.toml and tbump.toml current receive the release triple. The regex
    in tbump.toml is major.minor.patch, so current stores that triple.
    pyproject.toml, Meson, towncrier, and the Python package strings get
    the full PEP 440 version. The gauss-jacobi-quad crate gets the SemVer
    spelling. CITATION.cff date-released becomes today's UTC date
    (YYYY-MM-DD). Version checks do not write that field.
    """
    major, minor, patch = parse_version(version)
    triple = f"{major}.{minor}.{patch}"
    pep440, rust_version = spell_versions(version)
    root = _ROOT if root is None else root
    fpm = root / "fpm.toml"
    tbump = root / "tbump.toml"
    meson = root / "meson.build"
    doxy = root / "apidocs" / "Doxygen-GaussJacobiQuad.cfg"
    citation = root / "CITATION.cff"
    source = root / "src" / "gjp_version.f90"
    towncrier = root / "towncrier.toml"
    pyproject = root / "pyproject.toml"
    cargo_toml = root / "crates" / "gauss-jacobi-quad" / "Cargo.toml"
    cargo_lock = root / "Cargo.lock"
    core_c = root / "python" / "src" / "gauss_jacobi_quad" / "_core.c"
    init_py = root / "python" / "src" / "gauss_jacobi_quad" / "__init__.py"
    py_iface = root / "interfaces" / "PyInterface" / "gauss_jacobi_quad.py"
    pkg_test = root / "python" / "tests" / "test_package.py"
    released = datetime.now(timezone.utc).date().isoformat()
    citation_text = _replace_one(
        citation.read_text(),
        r"^version: .*",
        f"version: v{pep440}",
        citation,
    )
    citation_text = _replace_one(
        citation_text,
        r"^date-released: .*",
        f"date-released: {released}",
        citation,
    )
    updated = {
        fpm: _replace_one(
            fpm.read_text(),
            r'^version = "[^"]*"',
            f'version = "{triple}"',
            fpm,
        ),
        tbump: _replace_one(
            tbump.read_text(),
            r'^current = "[^"]*"',
            f'current = "{triple}"',
            tbump,
        ),
        towncrier: _replace_one(
            towncrier.read_text(),
            r'^version = "[^"]*"',
            f'version = "{pep440}"',
            towncrier,
        ),
        pyproject: _replace_one(
            pyproject.read_text(),
            r'^version = "[^"]*"',
            f'version = "{pep440}"',
            pyproject,
        ),
        cargo_toml: _replace_one(
            cargo_toml.read_text(),
            r'^version = "[^"]*"',
            f'version = "{rust_version}"',
            cargo_toml,
        ),
        cargo_lock: _replace_named_lock(
            cargo_lock.read_text(), rust_version, cargo_lock
        ),
        core_c: _replace_one(
            core_c.read_text(),
            r'PyModule_AddStringConstant\(module, "__version__", "[^"]*"\)',
            f'PyModule_AddStringConstant(module, "__version__", "{pep440}")',
            core_c,
        ),
        init_py: _replace_one(
            init_py.read_text(),
            r'__version__ = getattr\(_core, "__version__", "[^"]*"\)',
            f'__version__ = getattr(_core, "__version__", "{pep440}")',
            init_py,
        ),
        py_iface: _replace_one(
            py_iface.read_text(),
            r'^__version__ = "[^"]*"',
            f'__version__ = "{pep440}"',
            py_iface,
        ),
        pkg_test: _replace_one(
            pkg_test.read_text(),
            r'assert __version__ == "[^"]*"',
            f'assert __version__ == "{pep440}"',
            pkg_test,
        ),
        meson: _replace_one(
            meson.read_text(),
            r"version: '[^']*'",
            f"version: '{pep440}'",
            meson,
        ),
        doxy: _replace_one(
            doxy.read_text(),
            r"^PROJECT_NUMBER[ \t]*=.*",
            f'PROJECT_NUMBER          = "{pep440}"',
            doxy,
        ),
        citation: citation_text,
        source: source.read_text(),
    }
    fortran = updated[source]
    for name, value in (("major", major), ("minor", minor), ("patch", patch)):
        fortran = _replace_one(
            fortran,
            rf"^integer, parameter :: gjp_version_{name} = .*",
            f"integer, parameter :: gjp_version_{name} = {value}",
            source,
        )
    fortran = _replace_one(
        fortran,
        r'^character\(len=\*\), parameter :: gjp_version_string = ".*"',
        f'character(len=*), parameter :: gjp_version_string = "{pep440}"',
        source,
    )
    updated[source] = fortran
    for path, text in updated.items():
        path.write_text(text)
    return major, minor, patch


def main(argv: list[str]) -> int:
    if len(argv) == 3 and argv[1] == "--apply":
        major, minor, patch = apply_version(argv[2])
        print(f"{major} {minor} {patch}")
        return 0
    if len(argv) == 4 and argv[1] == "--check-fortran":
        major, minor, patch = parse_version(argv[3])
        got_major, got_minor, got_patch, got_string = fortran_constants(Path(argv[2]))
        if (got_major, got_minor, got_patch) != (
            major,
            minor,
            patch,
        ) or got_string != argv[3]:
            raise VersionError(
                f"{argv[2]} has {got_major}.{got_minor}.{got_patch} ({got_string!r}) "
                f"but the project version is {argv[3]!r} -> {major}.{minor}.{patch}"
            )
        print(f"{major} {minor} {patch}")
        return 0
    if len(argv) == 2:
        major, minor, patch = parse_version(argv[1])
        print(f"{major} {minor} {patch}")
        return 0
    sys.stderr.write(
        "usage: parse_gjp_version.py VERSION\n"
        "       parse_gjp_version.py --apply VERSION\n"
        "       parse_gjp_version.py --check-fortran SRC.f90 VERSION\n"
    )
    return 2


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv))
    except VersionError as exc:
        sys.stderr.write(f"error: {exc}\n")
        sys.exit(1)
