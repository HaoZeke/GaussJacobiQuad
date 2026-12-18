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
"""Assemble llms.txt, llms-full.txt, robots.txt, and sitemap.xml for the docs site."""

from __future__ import annotations

import argparse
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
ORG = DOCS / "orgmode"
BASE_URL = "https://gjq.rgoswami.me"


def build_llms_full() -> str:
    parts: list[str] = []
    parts.append((DOCS / "llms.txt").read_text(encoding="utf-8").strip())
    readme_org = ROOT / "readme.org"
    if readme_org.is_file():
        parts.append(
            "## Source: readme.org\n\n" + readme_org.read_text(encoding="utf-8").strip()
        )
    for org in sorted(ORG.rglob("*.org")):
        rel = org.relative_to(ROOT).as_posix()
        parts.append(f"## Source: {rel}\n\n" + org.read_text(encoding="utf-8").strip())
    return "\n\n---\n\n".join(parts) + "\n"


def build_sitemap(html_dir: Path, base_url: str) -> str:
    urls: list[str] = [
        f"{base_url}/",
        f"{base_url}/llms.txt",
        f"{base_url}/llms-full.txt",
    ]
    if html_dir.is_dir():
        for html in sorted(html_dir.rglob("*.html")):
            rel = html.relative_to(html_dir).as_posix()
            if rel == "index.html":
                continue
            if rel == "bench/index.html":
                urls.append(f"{base_url}/bench/")
                continue
            if rel.startswith("bench/"):
                continue
            urls.append(f"{base_url}/{rel}")
    seen: set[str] = set()
    entries: list[str] = []
    for u in urls:
        if u in seen:
            continue
        seen.add(u)
        entries.append(f"  <url><loc>{escape(u)}</loc></url>")
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "\n".join(entries)
        + "\n</urlset>\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "html")
    parser.add_argument("--base-url", default=BASE_URL)
    args = parser.parse_args()

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    base = args.base_url.rstrip("/")

    llms_txt = (DOCS / "llms.txt").read_text(encoding="utf-8")
    robots_txt = (DOCS / "robots.txt").read_text(encoding="utf-8")
    llms_full = build_llms_full()
    sitemap_xml = build_sitemap(out, base)
    for name in ("refs.bib", "stats.json"):
        (out / name).write_bytes((DOCS / name).read_bytes())

    (out / "llms.txt").write_text(llms_txt, encoding="utf-8")
    (out / "llms-full.txt").write_text(llms_full, encoding="utf-8")
    (out / "robots.txt").write_text(robots_txt, encoding="utf-8")
    (out / "sitemap.xml").write_text(sitemap_xml, encoding="utf-8")
    print(f"Wrote SEO/LLM assets into {out} (llms-full.txt: {len(llms_full)} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
