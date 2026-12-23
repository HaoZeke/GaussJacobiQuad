# BEGIN_HEADER
# -----------------------------------------------------------------------------
# Gauss-Jacobi Quadrature Implementation
# Authors: Rohit Goswami <rgoswami[at]ieee.org>
# Source: GaussJacobiQuad Library
# License: MIT
# GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
# -----------------------------------------------------------------------------
# END_HEADER
"""The stored Gauss-Legendre rules against a new 60-digit computation."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

pytest.importorskip("scipy")
pytest.importorskip("gmpy2")

from make_legendre_table import TARGET, table_text  # noqa: E402


def test_file_is_the_rounded_reference():
    assert TARGET.read_text(encoding="utf-8") == table_text()
