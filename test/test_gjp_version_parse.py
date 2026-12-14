# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""Findings 1-3: pre-release suffixes, a 2-component version, and compact bounds."""

import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "parse_gjp_version.py"


class VersionError(Exception):
    pass


def legacy_parse(version):
    """Parser in e84ad222 meson.build. Mis-handles rc suffixes, 1.2, and bounds."""
    parts = version.split(".")
    major = int(parts[0])
    minor = int(parts[1])
    patch = int(parts[2].split("-")[0].split("+")[0])
    return major, minor, patch


def parse_version(version):
    if SCRIPT.is_file():
        proc = subprocess.run(
            [sys.executable, str(SCRIPT), version],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise VersionError(proc.stderr.strip() or f"exit {proc.returncode}")
        return tuple(int(part) for part in proc.stdout.split())
    return legacy_parse(version)


class VersionParseTests(unittest.TestCase):
    def test_glued_prerelease(self):
        self.assertEqual(parse_version("1.2.0rc1"), (1, 2, 0))

    def test_hyphen_prerelease(self):
        self.assertEqual(parse_version("1.2.0-rc.1"), (1, 2, 0))

    def test_two_components_default_patch(self):
        self.assertEqual(parse_version("1.2"), (1, 2, 0))

    def test_build_metadata(self):
        self.assertEqual(parse_version("1.2.3+gabcdef"), (1, 2, 3))

    def test_dotted_dev_post_rc(self):
        self.assertEqual(parse_version("1.2.0.dev1"), (1, 2, 0))
        self.assertEqual(parse_version("1.2.3.post1"), (1, 2, 3))
        self.assertEqual(parse_version("1.2.0.rc1"), (1, 2, 0))
        self.assertEqual(parse_version("1.2.0rc.1"), (1, 2, 0))

    def test_fourth_component_rejected(self):
        with self.assertRaises(VersionError):
            parse_version("1.2.3.4")

    def test_junk_last_component_rejected(self):
        for version in ("1.2.3&x", "1.2.3/foo"):
            with self.subTest(version=version):
                with self.assertRaises(VersionError):
                    parse_version(version)

    def test_project_version(self):
        self.assertEqual(parse_version("0.2.6"), (0, 2, 6))

    def test_component_above_99_is_rejected(self):
        for version in ("1.100.0", "1.2.100", "100.0.0"):
            with self.subTest(version=version):
                with self.assertRaises(VersionError):
                    parse_version(version)

    def test_in_range_neighbors_do_not_collide(self):
        self.assertNotEqual(10000 * 1 + 100 * 99 + 99, 10000 * 2)
        self.assertEqual(parse_version("1.99.99"), (1, 99, 99))
        self.assertEqual(parse_version("2.0.0"), (2, 0, 0))

    def test_unchecked_packing_collides_past_99(self):
        self.assertEqual(10000 * 1 + 100 * 100 + 0, 10000 * 2)
        self.assertEqual(10000 * 1 + 100 * 2 + 100, 10000 * 1 + 100 * 3)

    def test_apply_keeps_suffix_outside_fpm(self):
        # --apply roots itself at the script's parent, so the copy is the tree.
        for version in ("1.2.0rc1", "1.2.0-rc.1"):
            with self.subTest(version=version):
                with tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    _copy_apply_tree(root)
                    snapshot = _package_snapshot(root)
                    proc = _apply(root, version)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertEqual(proc.stdout.strip(), "1 2 0")
                    fpm = (root / "fpm.toml").read_text()
                    meson = (root / "meson.build").read_text()
                    source = (root / "src" / "gjp_version.f90").read_text()
                    self.assertIn('version = "1.2.0"', fpm)
                    self.assertNotIn(version, fpm)
                    town = (root / "towncrier.toml").read_text()
                    self.assertIn(f'version = "{version}"', town)
                    self.assertNotIn('version = "1.2.0"', town)
                    self._check_package_versions(root, version, snapshot)
                    self.assertIn(f"version: '{version}'", meson)
                    self.assertIn(f'gjp_version_string = "{version}"', source)
                    self.assertIn("gjp_version_major = 1", source)
                    self.assertIn("gjp_version_minor = 2", source)
                    self.assertIn("gjp_version_patch = 0", source)

    def test_apply_rejects_fourth_component_without_writing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _copy_apply_tree(root)
            watched = (
                "fpm.toml",
                "meson.build",
                "src/gjp_version.f90",
                "towncrier.toml",
                *(rel for rel, _pattern, _template in _PACKAGE_VERSION_FILES),
            )
            before = {rel: (root / rel).read_text() for rel in watched}
            proc = _apply(root, "1.2.3.4")
            self.assertNotEqual(proc.returncode, 0)
            for rel, text in before.items():
                self.assertEqual((root / rel).read_text(), text)

    def test_apply_rejects_unmapped_spelling_without_writing(self):
        for version in ("1.2.0.post1", "1.2.0.rc1"):
            with self.subTest(version=version):
                with tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    _copy_apply_tree(root)
                    before = {rel: (root / rel).read_text() for rel in _APPLY_FILES}
                    proc = _apply(root, version)
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn(version, proc.stderr)
                    for rel, text in before.items():
                        self.assertEqual((root / rel).read_text(), text)

    def test_apply_rewrites_towncrier(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _copy_apply_tree(root)
            before = (root / "towncrier.toml").read_text()
            # The release hook rewrites this string. Pinning a past release
            # (0.2.6, then 0.2.8) fails on the next bump.
            match = re.search(r'(?m)^version = "([^"]+)"', before)
            self.assertIsNotNone(match)
            previous = match.group(1)
            self.assertNotEqual(previous, "9.9.9")
            snapshot = _package_snapshot(root)
            proc = _apply(root, "9.9.9")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "9 9 9")
            after = (root / "towncrier.toml").read_text()
            self.assertIn('version = "9.9.9"', after)
            self.assertNotIn(f'version = "{previous}"', after)
            self.assertIn('version = "9.9.9"', (root / "fpm.toml").read_text())
            self._check_package_versions(root, "9.9.9", snapshot)

    def test_apply_writes_semver_cargo_and_second_apply_is_noop(self):
        cases = {
            "9.9.9": "9.9.9",
            "1.2.0rc1": "1.2.0-rc.1",
            "1.2.0rc.1": "1.2.0-rc.1",
            "1.2.0a2": "1.2.0-alpha.2",
            "1.2.0b3": "1.2.0-beta.3",
            "1.2.0.dev4": "1.2.0-dev.4",
            "1.2.0.dev1": "1.2.0-dev.1",
        }
        for version, semver in cases.items():
            with self.subTest(version=version):
                with tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    _copy_apply_tree(root)
                    snapshot = _package_snapshot(root)
                    proc = _apply(root, version)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self._check_package_versions(root, version, snapshot)
                    cargo = (
                        root / "crates" / "gauss-jacobi-quad" / "Cargo.toml"
                    ).read_text()
                    self.assertRegex(cargo, rf'(?m)^version = "{re.escape(semver)}"')
                    lock = (root / "Cargo.lock").read_text()
                    self.assertIn(
                        f'name = "gauss-jacobi-quad"\nversion = "{semver}"',
                        lock,
                    )
                    pep440 = _pep440_form(version)
                    pyproject = (root / "pyproject.toml").read_text()
                    self.assertIn(f'version = "{pep440}"', pyproject)
                    meson = (root / "meson.build").read_text()
                    self.assertIn(f"version: '{pep440}'", meson)
                    core = (root / "python/src/gauss_jacobi_quad/_core.c").read_text()
                    needle = (
                        "PyModule_AddStringConstant"
                        f'(module, "__version__", "{pep440}")'
                    )
                    self.assertIn(needle, core)
                    fpm = (root / "fpm.toml").read_text()
                    triple = semver.split("-", 1)[0]
                    self.assertIn(f'version = "{triple}"', fpm)
                    tbump = (root / "tbump.toml").read_text()
                    self.assertRegex(tbump, rf'(?m)^current = "{re.escape(triple)}"')
                    after = {rel: (root / rel).read_bytes() for rel in _APPLY_FILES}
                    again = _apply(root, version)
                    self.assertEqual(again.returncode, 0, again.stderr)
                    for rel, blob in after.items():
                        self.assertEqual((root / rel).read_bytes(), blob)

    def _check_package_versions(self, root, version, snapshot):
        for rel, pattern, template in _PACKAGE_VERSION_FILES:
            with self.subTest(file=rel):
                text = snapshot[rel]
                match = re.search(pattern, text)
                self.assertIsNotNone(match)
                old = template.format(match.group(1))
                if rel in _RUST_VERSION_FILES:
                    written = _semver_form(version)
                elif rel in _TRIPLE_VERSION_FILES:
                    written = _semver_form(version).split("-", 1)[0]
                else:
                    written = _pep440_form(version)
                new = template.format(written)
                self.assertIn(old, text)
                expected = text.replace(old, new, 1)
                self.assertNotEqual(expected, text)
                self.assertEqual((root / rel).read_text(), expected)


_RUST_VERSION_FILES = {
    "crates/gauss-jacobi-quad/Cargo.toml",
    "Cargo.lock",
}
_TRIPLE_VERSION_FILES = {"tbump.toml"}


def _pep440_form(version: str) -> str:
    """PEP 440 spelling the apply test expects outside Cargo."""
    match = re.fullmatch(
        r"(\d+\.\d+\.\d+)(a|b|rc)\.(\d+)",
        version,
        flags=re.IGNORECASE,
    )
    if match is None:
        return version
    release, tag, num = match.groups()
    return f"{release}{tag.lower()}{num}"


def _semver_form(version: str) -> str:
    """SemVer spelling the apply test expects in the Cargo files."""
    version = _pep440_form(version)
    match = re.fullmatch(
        r"(\d+\.\d+\.\d+)(?:(a|b|rc)(\d+)|\.dev(\d+))",
        version,
        flags=re.IGNORECASE,
    )
    if match is None:
        return version
    release, tag, num, dev = match.groups()
    if dev is not None:
        return f"{release}-dev.{dev}"
    name = {"a": "alpha", "b": "beta", "rc": "rc"}[tag.lower()]
    return f"{release}-{name}.{num}"


_PACKAGE_VERSION_FILES = (
    (
        "pyproject.toml",
        r'(?m)^version = "([^"]+)"',
        'version = "{}"',
    ),
    (
        "crates/gauss-jacobi-quad/Cargo.toml",
        r'(?m)^version = "([^"]+)"',
        'version = "{}"',
    ),
    (
        "Cargo.lock",
        r'name = "gauss-jacobi-quad"\nversion = "([^"]+)"',
        'name = "gauss-jacobi-quad"\nversion = "{}"',
    ),
    (
        "python/src/gauss_jacobi_quad/_core.c",
        r'PyModule_AddStringConstant\(module, "__version__", "([^"]+)"\)',
        'PyModule_AddStringConstant(module, "__version__", "{}")',
    ),
    (
        "python/src/gauss_jacobi_quad/__init__.py",
        r'__version__ = getattr\(_core, "__version__", "([^"]+)"\)',
        '__version__ = getattr(_core, "__version__", "{}")',
    ),
    (
        "interfaces/PyInterface/gauss_jacobi_quad.py",
        r'(?m)^__version__ = "([^"]+)"',
        '__version__ = "{}"',
    ),
    (
        "python/tests/test_package.py",
        r'assert __version__ == "([^"]+)"',
        'assert __version__ == "{}"',
    ),
    (
        "tbump.toml",
        r'(?m)^current = "([^"]+)"',
        'current = "{}"',
    ),
)


_APPLY_FILES = (
    "fpm.toml",
    "meson.build",
    "apidocs/Doxygen-GaussJacobiQuad.cfg",
    "CITATION.cff",
    "src/gjp_version.f90",
    "scripts/parse_gjp_version.py",
    "towncrier.toml",
    *(rel for rel, _pattern, _template in _PACKAGE_VERSION_FILES),
)


def _package_snapshot(root: Path) -> dict:
    return {
        rel: (root / rel).read_text()
        for rel, _pattern, _template in _PACKAGE_VERSION_FILES
    }


def _copy_apply_tree(dest: Path) -> None:
    for rel in _APPLY_FILES:
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / rel, target)


def _apply(root: Path, version: str) -> subprocess.CompletedProcess[str]:
    script = root / "scripts" / "parse_gjp_version.py"
    return subprocess.run(
        [sys.executable, str(script), "--apply", version],
        capture_output=True,
        text=True,
    )


if __name__ == "__main__":
    unittest.main()
