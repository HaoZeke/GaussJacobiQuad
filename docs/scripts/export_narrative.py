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
"""Export docs/orgmode/*.org → docs/site/*.html with site-root-relative nav.

Invoked by docs/scripts/build_docs.sh. Avoids bash while-read + heredoc stdin
races that stalled GHA after the first org file.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[2]
ORG = ROOT / "docs" / "orgmode"
SITE = ROOT / "docs" / "site"
API_HREF = os.environ.get("GJP_DOCS_API_HREF", "../../html/index.html")

TRACKER = (
    '<script defer src="https://antics-api.turtletech.us/antics.js"'
    ' data-token="482cffac762a401db027f91133951573"></script>'
)

NAV_TARGETS = [
    ("Hub", "index.html"),
    ("Quickstart", "tutorials/quickstart.html"),
    ("Bindings", "howto/bindings.html"),
    ("CAF", "howto/caf.html"),
    ("Methods", "explanation/methods.html"),
    ("Fortran API", "reference/fortran-api.html"),
    ("Methods list", "reference/method-names.html"),
    ("Cite", "explanation/citation.html"),
    ("Usage", "stats.html"),
]

CSS = (
    ":root { --fg: #1a1a1a; --muted: #555; --link: #0b5fff;\n"
    "  --bg: #fafafa; --code-bg: #f0f0f0; }\n"
    "@media (prefers-color-scheme: dark) {\n"
    "  :root { --fg: #e8e8e8; --muted: #aaa; --link: #6db3ff;\n"
    "    --bg: #121212; --code-bg: #1e1e1e; }\n"
    "}\n"
    "body { overflow-wrap: anywhere;\n"
    "  font-family: 'Atkinson Hyperlegible', system-ui, sans-serif;\n"
    "  line-height: 1.55;\n"
    "  max-width: 52rem; margin: 1.5rem auto; padding: 0 1rem;\n"
    "  color: var(--fg); background: var(--bg); }\n"
    "a { color: var(--link); }\n"
    "nav.site { font-size: 0.95rem; margin-bottom: 1.5rem;\n"
    "  padding-bottom: 0.75rem; border-bottom: 1px solid var(--muted); }\n"
    "nav.site a { display:inline-block; padding-block:.55rem; margin-right:.75rem; }\n"
    "pre, code { font-family: ui-monospace, monospace;\n"
    "  background: var(--code-bg); }\n"
    "pre { padding: 0.75rem 1rem; overflow-x: auto; border-radius: 4px; }\n"
    "table { border-collapse: collapse; width: 100%; margin: 1rem 0; }\n"
    "th, td { border: 1px solid var(--muted); padding: 0.35rem 0.6rem;\n"
    "  text-align: left; }\n"
    "h1, h2, h3 { line-height: 1.25; }\n"
    ".muted { color: var(--muted); font-size: 0.9rem; }\n"
)


def credits(prefix: str) -> str:
    template = (ROOT / "docs" / "credits.html").read_text(encoding="utf-8")
    template = template.replace("@BADGES@", prefix + "badges/")
    return template.replace("@CITE@", prefix + "explanation/citation.html").replace(
        "@STATS@", prefix + "stats.html"
    )


def prepare_doxygen() -> None:
    theme = ROOT / "apidocs" / "doxyYoda" / "html"
    if not theme.is_dir():
        return
    header = (theme / "header.html").read_text(encoding="utf-8")
    footer = (theme / "footer.html").read_text(encoding="utf-8")
    tracker = '<script defer src="https://antics-api.turtletech.us/antics.js"></script>'
    start = footer.index('<div class="doxyyoda-attrib"')
    end = footer.index("</div>", start) + len("</div>")
    if header.count(tracker) != 1:
        raise ValueError("Expected one Antics script in the doxyYoda header")
    (theme / "gjq-header.html").write_text(
        header.replace(tracker, TRACKER), encoding="utf-8"
    )
    (theme / "gjq-footer.html").write_text(
        footer[:start] + credits("$relpath^narrative/") + footer[end:], encoding="utf-8"
    )


def load_stats() -> dict:
    return json.loads((ROOT / "docs" / "stats.json").read_text(encoding="utf-8"))


def usage_table(stats: dict) -> str:
    counts = stats["totals"]
    return (
        "<table><caption>Downloads on record, "
        f'{stats["updated_utc"][:10]} UTC</caption>'
        '<thead><tr><th scope="col">Source</th>'
        '<th scope="col">Downloads</th></tr></thead>'
        '<tbody><tr><th scope="row">PyPI</th>'
        f'<td>{counts["pypi_downloads"]:,}</td></tr>'
        '<tr><th scope="row">crates.io</th>'
        f'<td>{counts["crates_downloads"]:,}</td></tr></tbody></table>'
    )


def adoption_summary(stats: dict, img_href: str) -> str:
    """Summary table and download chart for the usage page."""
    totals = stats["totals"]
    github = stats.get("github") or {}
    scholarly = stats.get("scholarly") or {}
    works = [
        row
        for row in scholarly.get("works", [])
        if isinstance(row, dict) and row.get("own", True)
    ]
    zenodo_downloads = int(
        scholarly.get("zenodo_downloads") or totals.get("zenodo_downloads") or 0
    )
    zenodo_views = int(scholarly.get("zenodo_views") or 0)
    channels: list[str] = []
    if stats.get("pypi"):
        channels.append("PyPI")
    if stats.get("crates"):
        channels.append("crates.io")
    if zenodo_downloads:
        channels.append("Zenodo")
    if int(totals.get("github_release_downloads") or 0):
        channels.append("GitHub releases")
    scope = " + ".join(channels)
    rows = (
        ("Total downloads", f"{int(totals['all_downloads']):,}", scope),
        (
            "GitHub community",
            (
                f"{int(github.get('stars', 0)):,} stars | "
                f"{int(github.get('forks', 0)):,} forks"
            ),
            (
                f"{int(github.get('release_count', 0))} releases "
                f"({github.get('latest_tag', 'n/a')})"
            ),
        ),
        (
            "Scholarly citations",
            f"{int(totals.get('citations', 0)):,}",
            f"{len(works)} tracked DOI",
        ),
        (
            "Zenodo archive",
            f"{zenodo_downloads:,} unique downloads",
            f"{zenodo_views:,} unique views",
        ),
    )
    body = "".join(
        "<tr>" f'<th scope="row">{label}</th><td>{value}</td><td>{detail}</td>' "</tr>"
        for label, value, detail in rows
    )
    updated = str(stats.get("updated_utc", ""))[:10]
    return (
        "<table><caption>Adoption summary</caption>"
        '<thead><tr><th scope="col">Metric</th>'
        '<th scope="col">Value</th><th scope="col">Scope</th></tr></thead>'
        f"<tbody>{body}</tbody></table>"
        f'<figure><img src="{img_href}" '
        'alt="Cumulative downloads by distribution channel">'
        "<figcaption>Cumulative tracked downloads as of "
        f"{updated} UTC.</figcaption>"
        "</figure>"
    )


def export_one(src: Path) -> None:
    rel = src.relative_to(ORG).as_posix()
    dest = SITE / PurePosixPath(rel).with_suffix(".html")
    dest.parent.mkdir(parents=True, exist_ok=True)
    title = PurePosixPath(rel).stem
    print(f"  pandoc {rel} ...", flush=True)
    with tempfile.NamedTemporaryFile(
        mode="w+", encoding="utf-8", suffix=".html", delete=False
    ) as tmp:
        tmp_path = Path(tmp.name)
    try:
        subprocess.run(
            [
                "pandoc",
                str(src),
                "-f",
                "org",
                "-t",
                "html5",
                "-s",
                # KaTeX, not --mathjax: pandoc 3.1.11.1's MathJax template
                # also loads polyfill.io.
                "--katex",
                "--css=style.css",
                f"--metadata=title={title}",
                "-o",
                str(tmp_path),
            ],
            check=True,
            stdin=subprocess.DEVNULL,
            timeout=60,
        )
        parts = PurePosixPath(rel).parts
        depth = max(0, len(parts) - 1)
        prefix = "../" * depth
        links = [f'<a href="{prefix}{t}">{lab}</a>' for lab, t in NAV_TARGETS]
        api_link = f"{prefix}{API_HREF}"
        nav = (
            '<nav class="site">'
            + "\n".join(links)
            + '\n<span class="muted">·</span>\n'
            + f'<a href="{api_link}">Doxygen API</a></nav>'
        )
        html = tmp_path.read_text(encoding="utf-8")
        css = f"{prefix}style.css"
        html = re.sub(r'href="style\.css"', f'href="{css}"', html)
        html = re.sub(r'href="([^"]+)\.org"', r'href="\1.html"', html)
        html = re.sub(r"href='([^']+)\.org'", r"href='\1.html'", html)
        html = html.replace("</head>", TRACKER + "\n</head>", 1)
        if rel == "stats.org":
            stats = load_stats()
            chart = prefix + "adoption_summary.svg"
            html = html.replace(
                "<!-- usage-table -->",
                usage_table(stats) + adoption_summary(stats, chart),
            )
        html = html.replace("</body>", credits(prefix) + "\n</body>", 1)
        if "<body>" in html:
            html = html.replace("<body>", "<body>\n" + nav + "\n", 1)
        else:
            html = nav + html
        dest.write_text(html, encoding="utf-8")
        print(f"  depth={depth} api={api_link} -> {dest}", flush=True)
    finally:
        tmp_path.unlink(missing_ok=True)


def main() -> int:
    if not shutil_which("pandoc"):
        print("error: pandoc is required for narrative docs", file=sys.stderr)
        return 1
    prepare_doxygen()
    SITE.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ROOT / "docs" / "badges", SITE / "badges", dirs_exist_ok=True)
    chart = ROOT / "docs" / "build" / "meerkat" / "adoption_summary.svg"
    if chart.is_file():
        shutil.copyfile(chart, SITE / "adoption_summary.svg")
    (SITE / "style.css").write_text(CSS, encoding="utf-8")
    org_files = sorted(ORG.rglob("*.org"))
    print(
        f"==> Exporting {len(org_files)} org files → {SITE} "
        f"(API href from site root: {API_HREF})",
        flush=True,
    )
    for src in org_files:
        export_one(src)
    print(f"==> Narrative site: {SITE}", flush=True)
    return 0


def shutil_which(cmd: str) -> str | None:
    from shutil import which

    return which(cmd)


if __name__ == "__main__":
    sys.exit(main())
