#!/usr/bin/env bash
# Bump version strings across release-managed files. Invoked by cog pre_bump_hooks.
set -euo pipefail

version="${1:?usage: set_version.sh <semver>}"

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"

# Python rewrites the files. fpm.toml receives only major.minor.patch because
# fpm rejects pre-release text. tbump.toml current receives that same
# release triple: its regex is major.minor.patch. towncrier.toml, meson.build, pyproject.toml,
# and the Python package version strings receive the full PEP 440 version.
# crates/gauss-jacobi-quad/Cargo.toml and the gauss-jacobi-quad entry in
# Cargo.lock receive the SemVer spelling: 1.2.0a2, 1.2.0b3, 1.2.0rc1, and
# 1.2.0.dev4 become 1.2.0-alpha.2, 1.2.0-beta.3, 1.2.0-rc.1, and
# 1.2.0-dev.4. 1.2.0rc.1 is written as 1.2.0rc1 on the PEP 440 files and
# as 1.2.0-rc.1 on the crate. 1.2.0.dev1 stays 1.2.0.dev1 on the PEP 440
# files and is 1.2.0-dev.1 on the crate. A plain X.Y.Z stays the same
# text. A spelling with no SemVer form exits with an error before any
# file is written. The same path is what BSD sed would need instead of
# GNU sed -i.
python3 "$root/scripts/parse_gjp_version.py" --apply "$version"

echo "set_version.sh: updated project files to ${version}"
