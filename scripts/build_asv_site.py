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
"""Publish ASV results into an interactive asv-tachyon dashboard directory.

Runs ``asv publish`` into ``--html-dir``, overlays the ``asv-tachyon`` UI, and
writes ``commits.json`` + ``site.json`` sidecars for commit subjects and
cross-links back to the unified Doxygen (doxyYoda) documentation site.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _run(cmd: list[str], cwd: Path) -> None:
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, check=True)


def _find_tool(name: str) -> str:
    found = shutil.which(name)
    if found:
        return found
    candidate = Path(sys.executable).resolve().parent / name
    if candidate.is_file():
        return str(candidate)
    raise FileNotFoundError(
        f"Required executable {name!r} not found on PATH or next to {sys.executable}"
    )


def _write_sidecars(
    html_dir: Path, repo_root: Path, docs_url: str, repo_url: str, bench_url: str
) -> None:
    idx_path = html_dir / "index.json"
    if not idx_path.is_file():
        raise FileNotFoundError(f"Expected {idx_path} after asv publish")
    idx = json.loads(idx_path.read_text(encoding="utf-8"))

    by_hash: dict[str, str] = {}
    by_rev: dict[str, str] = {}
    for rev, commit_hash in idx.get("revision_to_hash", {}).items():
        try:
            subj = subprocess.check_output(
                ["git", "log", "-1", "--format=%s", commit_hash],
                cwd=repo_root,
                text=True,
                stderr=subprocess.DEVNULL,
            ).strip()
        except Exception:
            subj = ""
        if subj:
            by_hash[commit_hash] = subj
            by_rev[str(rev)] = subj

    (html_dir / "commits.json").write_text(
        json.dumps({"by_revision": by_rev, "by_hash": by_hash, **by_hash}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    (html_dir / "site.json").write_text(
        json.dumps(
            {
                "project": "GaussJacobiQuad",
                "title": "GaussJacobiQuad benchmarks",
                "docs_url": docs_url,
                "repo_url": repo_url,
                "bench_url": bench_url,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=ROOT / ".asv" / "results",
        help="Path to ASV results directory (default: .asv/results)",
    )
    parser.add_argument(
        "--html-dir",
        type=Path,
        default=ROOT / ".asv" / "html",
        help="Output dir for published asv-tachyon dashboard (default: .asv/html)",
    )
    parser.add_argument("--docs-url", default="https://gjq.rgoswami.me/")
    parser.add_argument(
        "--repo-url", default="https://github.com/HaoZeke/GaussJacobiQuad"
    )
    parser.add_argument("--bench-url", default="https://gjq.rgoswami.me/bench/")
    args = parser.parse_args()

    results_dir = args.results_dir.resolve()
    html_dir = args.html_dir.resolve()
    if not results_dir.is_dir() or not any(results_dir.rglob("*.json")):
        print(f"No ASV result JSON files found under {results_dir}; skip publish.")
        return 1

    asv_bin = _find_tool("asv")
    tachyon_bin = _find_tool("asv-tachyon")

    base_conf = json.loads((ROOT / "asv.conf.json").read_text(encoding="utf-8"))
    base_conf["repo"] = str(ROOT)
    base_conf["benchmark_dir"] = str(ROOT / "benchmarks")
    base_conf["results_dir"] = str(results_dir)
    base_conf["html_dir"] = str(html_dir)

    html_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="gjp_asv_conf_") as td:
        conf_path = Path(td) / "asv.conf.json"
        conf_path.write_text(json.dumps(base_conf, indent=2) + "\n", encoding="utf-8")
        _run([asv_bin, "publish", "--config", str(conf_path)], cwd=ROOT)

    _run([tachyon_bin, "install", "--no-backup", str(html_dir)], cwd=ROOT)
    _write_sidecars(html_dir, ROOT, args.docs_url, args.repo_url, args.bench_url)

    for required in ("index.html", "index.json", "commits.json", "site.json"):
        path = html_dir / required
        if not path.is_file():
            raise FileNotFoundError(f"Missing expected published file: {path}")
    print(f"Published asv-tachyon dashboard -> {html_dir / 'index.html'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
