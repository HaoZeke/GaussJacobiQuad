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
"""Assemble llms.txt, llms-full.txt, robots.txt, and sitemap.xml for the docs site.

Every page of the manual also gets its own address in rel="canonical" and og:url.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
ORG = DOCS / "orgmode"
BASE_URL = "https://gjq.rgoswami.me"
PAGE_URL_MARK = "@PAGE_URL@"  # from HEAD_EXTRA in export_doxygen_pages.py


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


def page_url(rel: str, base_url: str) -> str:
    """Return the address of the page with the path rel below the site root."""
    if rel == "index.html" or rel.endswith("/index.html"):
        rel = rel[: -len("index.html")]
    return f"{base_url}/{rel}"


def write_page_urls(html_dir: Path, base_url: str) -> int:
    """Put each page's address in place of PAGE_URL_MARK; return their number."""
    mark = PAGE_URL_MARK.encode()
    count = 0
    for html in html_dir.rglob("*.html"):
        page = html.read_bytes()
        if mark in page:
            rel = html.relative_to(html_dir).as_posix()
            url = escape(page_url(rel, base_url), {'"': "&quot;"})
            html.write_bytes(page.replace(mark, url.encode()))
            count += 1
    return count


def build_sitemap(html_dir: Path, base_url: str) -> str:
    urls: list[str] = [
        f"{base_url}/",
        f"{base_url}/llms.txt",
        f"{base_url}/llms-full.txt",
    ]
    if html_dir.is_dir():
        for html in sorted(html_dir.rglob("*.html")):
            rel = html.relative_to(html_dir).as_posix()
            if rel.startswith("bench/") and rel != "bench/index.html":
                continue
            urls.append(page_url(rel, base_url))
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
    pages = write_page_urls(out, base)
    print(f"Wrote SEO/LLM assets into {out} (llms-full.txt: {len(llms_full)} bytes)")
    print(f"Wrote the page address into {pages} pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
