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
import hashlib
import json
import subprocess
from pathlib import Path
from xml.sax.saxutils import escape

from export_doxygen_pages import TRACKER, credits

REPORT = "https://scimap.rgoswami.me/reports/GaussJacobiQuad"
SNAPPER = (
    '<script defer src="https://snapper.turtletech.us/sembr.js"'
    ' data-sembr-engine="wasm"></script>'
)
BENCH_FOOTER = """<style>
body > #root {{
  height: auto;
  min-height: 100%;
}}
#root .topbar {{
  flex-wrap: wrap;
}}
#root .seg-scroll {{
  max-width: 100%;
  flex-wrap: wrap;
  border-radius: 1rem;
}}
#root .search-wrap {{
  flex-basis: 12rem;
}}
@media (max-width: 72rem) {{
  #root .topbar {{
    position: static;
  }}
  #root .seg-scroll {{
    flex-basis: 100%;
  }}
}}
.gjq-services .doxyyoda-attrib {{
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: center;
  gap: .5rem 1rem;
  padding: 1rem 1rem 4rem;
}}
</style>
<footer class="gjq-services">{}</footer>"""

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
ORG = DOCS / "orgmode"
BASE_URL = "https://gjq.rgoswami.me"
PAGE_URL_MARK = "@PAGE_URL@"  # from HEAD_EXTRA in export_doxygen_pages.py


def build_manual_text() -> str:
    parts: list[str] = []
    parts.append((DOCS / "llms.txt").read_text(encoding="utf-8").strip())
    readme_org = ROOT / "README.org"
    if readme_org.is_file():
        parts.append(
            "## Source: README.org\n\n" + readme_org.read_text(encoding="utf-8").strip()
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


def write_benchmark_help(path: Path, footer: str) -> None:
    """Keep the manual and the results reachable when the chart scripts fail."""
    body = subprocess.run(
        ["pandoc", "-f", "org", "-t", "html5", str(DOCS / "benchmark-unavailable.org")],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    path.write_text(
        f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex">
<title>Benchmark help | GaussJacobiQuad</title>
{TRACKER}
{SNAPPER}
<style>
:root {{color-scheme: light dark}}
body {{
  margin: auto;
  max-width: 42rem;
  padding: 1rem;
  font: 1.1rem/1.6 system-ui, sans-serif;
}}
h1 {{font-size: 1.6rem; line-height: 1.25}}
a {{text-underline-offset: .18em}}
html:not([data-sembr]) .sembr-toggle {{display: none}}
</style>
</head>
<body>
<main>{body}</main>
{footer}
</body>
</html>
""",
        encoding="utf-8",
    )


def add_benchmark_services(html_dir: Path) -> None:
    """Keep the reader controls outside the dashboard's application root."""
    index = html_dir / "bench" / "index.html"
    if not index.is_file():
        return
    page = index.read_text(encoding="utf-8")
    footer = BENCH_FOOTER.format(credits("../"))
    error = index.with_name("error.html")
    if error.is_file():
        write_benchmark_help(error, footer)
    if footer in page and TRACKER in page and SNAPPER in page:
        return
    if page.count("</head>") != 1 or page.count("</body>") != 1:
        raise ValueError(f"Expected one head and body in {index}")
    if any(tag in page for tag in ("antics.js", "sembr.js", "gjq-services")):
        raise ValueError(f"Unexpected reader controls in {index}")
    page = page.replace("</head>", f"{TRACKER}\n{SNAPPER}\n</head>")
    index.write_text(page.replace("</body>", footer + "\n</body>"), encoding="utf-8")


def link_report(page: bytes, rel: str) -> bytes:
    """On the two landing pages, link the matching badge to the full report."""
    section = {"stats.html": "adoption", "explanation_citation.html": "citation"}.get(
        rel
    )
    if not section:
        return page
    footer = credits("").strip().encode()
    if page.count(footer) != 1:
        raise ValueError(f"Expected the manual footer in {rel}")
    linked = footer.replace(
        f'href="{rel}"'.encode(), f'href="{REPORT}#{section}"'.encode()
    )
    return page.replace(footer, linked)


def write_page_urls(html_dir: Path, base_url: str) -> int:
    """Put each page's address in place of PAGE_URL_MARK; return their number."""
    mark = PAGE_URL_MARK.encode()
    count = 0
    for html in html_dir.rglob("*.html"):
        page = html.read_bytes()
        if mark in page:
            rel = html.relative_to(html_dir).as_posix()
            url = escape(page_url(rel, base_url), {'"': "&quot;"})
            html.write_bytes(link_report(page, rel).replace(mark, url.encode()))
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


def write_well_known(out: Path, base: str) -> None:
    sec_src = DOCS / ".well-known" / "security.txt"
    if not sec_src.is_file():
        raise FileNotFoundError(f"missing signed security.txt at {sec_src}")
    wk = out / ".well-known"
    wk.mkdir(parents=True, exist_ok=True)
    (wk / "security.txt").write_text(sec_src.read_text(encoding="utf-8"), encoding="utf-8")

    slug = "gaussjacobiquad"
    skill_dir = wk / "agent-skills" / slug
    skill_dir.mkdir(parents=True, exist_ok=True)
    desc = (
        "Fast O(n) Gauss-Jacobi, Gauss-Radau, and Gauss-Lobatto quadrature "
        "in Fortran, C, Python (DLPack), and Rust."
    )
    skill_body = (
        f"---\n"
        f"name: {slug}\n"
        f'description: "Use GaussJacobiQuad documentation ({base}/) for O(n) quadrature APIs, methods, and benchmarks."\n'
        f"---\n\n"
        f"# GaussJacobiQuad\n\n"
        f"{desc}\n\n"
        f"## Discovery Endpoints\n\n"
        f"- Documentation index: {base}/llms.txt\n"
        f"- Full plain-text manual: {base}/llms-full.txt\n"
        f"- Sitemap: {base}/sitemap.xml\n"
        f"- Source repository: https://github.com/HaoZeke/GaussJacobiQuad\n"
    )
    skill_bytes = skill_body.encode("utf-8")
    (skill_dir / "SKILL.md").write_bytes(skill_bytes)
    digest = "sha256:" + hashlib.sha256(skill_bytes).hexdigest()
    index = {
        "$schema": "https://schemas.agentskills.io/discovery/0.2.0/schema.json",
        "skills": [
            {
                "name": slug,
                "type": "skill-md",
                "description": desc,
                "url": f"{base}/.well-known/agent-skills/{slug}/SKILL.md",
                "digest": digest,
            }
        ],
    }
    (wk / "agent-skills" / "index.json").write_text(
        json.dumps(index, indent=2) + "\n", encoding="utf-8"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "html")
    parser.add_argument("--base-url", default=BASE_URL)
    args = parser.parse_args()

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    base = args.base_url.rstrip("/")

    index_txt = (DOCS / "llms.txt").read_text(encoding="utf-8")
    robots_txt = (DOCS / "robots.txt").read_text(encoding="utf-8")
    manual_text = build_manual_text()
    sitemap_xml = build_sitemap(out, base)
    for name in ("refs.bib", "stats.json"):
        (out / name).write_bytes((DOCS / name).read_bytes())

    (out / "llms.txt").write_text(index_txt, encoding="utf-8")
    (out / "llms-full.txt").write_text(manual_text, encoding="utf-8")
    (out / "robots.txt").write_text(robots_txt, encoding="utf-8")
    (out / "sitemap.xml").write_text(sitemap_xml, encoding="utf-8")
    write_well_known(out, base)
    add_benchmark_services(out)
    pages = write_page_urls(out, base)
    print(f"Wrote discovery assets into {out} (llms-full.txt: {len(manual_text)} bytes)")
    print(f"Wrote the page address into {pages} pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
