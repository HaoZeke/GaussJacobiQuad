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
"""Export README.org and docs/orgmode/**/*.org into Doxygen Markdown pages.

All narrative and reference documentation renders through Doxygen + doxyYoda
so the entire site shares one theme, navigation tree, search index, MathJax 3
pipeline, and footer.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path, PurePosixPath
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
ORG = ROOT / "docs" / "orgmode"
OUT = ROOT / "docs" / "build" / "doxygen"
DOCS = ROOT / "docs"
SITE_URL = "https://gjq.rgoswami.me/"
# Browsers break a line after the hyphen of 1.1e-16; reading.css has the class.
EXPONENT_RE = re.compile(r"\W*\d+(?:\.\d+)?e-\d+\W*")

TRACKER = (
    '<script defer src="https://antics-api.turtletech.us/antics.js"'
    ' data-token="482cffac762a401db027f91133951573" data-errors="true"></script>'
)

# Doxygen shares a header between pages. The sitemap step replaces
# @PAGE_URL@ with the address of each finished page.
HEAD_EXTRA = (
    '<link rel="stylesheet" href="$relpath^reading.css">\n'
    '<link rel="canonical" href="@PAGE_URL@">\n'
    '<link rel="alternate" type="text/markdown" href="$relpath^llms.txt">\n'
    '<link rel="service-doc" type="application/json"'
    ' href="$relpath^.well-known/agent-skills/index.json">\n'
    '<link rel="icon" type="image/svg+xml" href="$relpath^favicon.svg">\n'
    '<link rel="icon" type="image/png" sizes="48x48"'
    ' href="$relpath^favicon-48x48.png">\n'
    '<link rel="apple-touch-icon" sizes="180x180"'
    ' href="$relpath^apple-touch-icon.png">\n'
    '<meta name="description" content="GaussJacobiQuad: fast O(n) Gauss-Jacobi, '
    "Gauss-Radau and Gauss-Lobatto quadrature in modern Fortran, C, Python (DLPack), "
    'and Rust, checked against 60-digit rules.">\n'
    '<meta property="og:title" content="GaussJacobiQuad Documentation">\n'
    '<meta property="og:description" content="Fast O(n) Gauss-Jacobi, Gauss-Radau '
    'and Gauss-Lobatto quadrature in Fortran, C, Python (DLPack), and Rust.">\n'
    '<meta property="og:type" content="website">\n'
    '<meta property="og:url" content="@PAGE_URL@">\n'
    '<meta property="og:site_name" content="GaussJacobiQuad">\n'
    '<meta property="og:image" content="https://gjq.rgoswami.me/og-card.png">\n'
    '<meta property="og:image:type" content="image/png">\n'
    '<meta property="og:image:width" content="1200">\n'
    '<meta property="og:image:height" content="630">\n'
    '<meta property="og:image:alt"'
    ' content="GaussJacobiQuad: O(n) Gauss-Jacobi quadrature">\n'
    '<meta name="twitter:card" content="summary_large_image">\n'
    '<meta name="twitter:image" content="https://gjq.rgoswami.me/og-card.png">\n'
    '<script type="application/ld+json">\n'
    '{"@context":"https://schema.org","@type":"SoftwareSourceCode",'
    '"name":"GaussJacobiQuad","url":"https://gjq.rgoswami.me/",'
    '"codeRepository":"https://github.com/HaoZeke/GaussJacobiQuad",'
    '"license":"https://opensource.org/licenses/MIT",'
    '"programmingLanguage":["Fortran","C","Python","Rust"],'
    '"author":{"@type":"Person","name":"Rohit Goswami","url":"https://rgoswami.me/"}}\n'
    "</script>"
)

TITLE_LINKS = (
    '<a href="$relpath^guide.html">Guide</a>'
    '<a href="$relpath^bench/">Benchmarks</a>'
    '<a href="https://pypi.org/project/gauss-jacobi-quad/">PyPI</a>'
    '<a href="https://crates.io/crates/gauss-jacobi-quad">crates.io</a>'
    '<a href="https://github.com/HaoZeke/GaussJacobiQuad">GitHub</a>'
)

MAINPAGE_HERO = (
    "\\htmlonly\n"
    '<section class="doxyyoda-hero" aria-label="GaussJacobiQuad overview">\n'
    '  <div class="doxyyoda-hero__copy">\n'
    '    <div class="doxyyoda-hero__brand">\n'
    '      <span class="doxyyoda-hero__eyebrow">O(n) Certified Quadrature</span>\n'
    "    </div>\n"
    '    <h1 class="doxyyoda-hero__title">GaussJacobiQuad</h1>\n'
    '    <p class="doxyyoda-hero__lead">'
    "True O(n) Gauss-Jacobi, Gauss-Radau and Gauss-Lobatto rules in Fortran, C11, "
    "Python (DLPack v1.0), and Rust backed by rgsafemath certified SIMD/EFT "
    "primitives.</p>\n"
    '    <div class="doxyyoda-badges">\n'
    '      <a href="https://doi.org/10.5281/zenodo.8285111">'
    '<img src="https://zenodo.org/badge/667604312.svg" alt="DOI"></a>\n'
    '      <a href="https://github.com/HaoZeke/GaussJacobiQuad/actions/'
    'workflows/build_test.yml">'
    '<img src="https://github.com/HaoZeke/GaussJacobiQuad/actions/'
    'workflows/build_test.yml/badge.svg" alt="Build and Test"></a>\n'
    '      <a href="https://github.com/HaoZeke/GaussJacobiQuad/actions/'
    'workflows/build_docs.yml">'
    '<img src="https://github.com/HaoZeke/GaussJacobiQuad/actions/'
    'workflows/build_docs.yml/badge.svg" alt="Docs"></a>\n'
    "    </div>\n"
    '    <div class="doxyyoda-hero__actions">\n'
    '      <a class="doxyyoda-btn doxyyoda-btn--primary"'
    ' href="tutorials_quickstart.html">Quickstart</a>\n'
    '      <a class="doxyyoda-btn doxyyoda-btn--ghost"'
    ' href="explanation_benchmarks.html">Benchmarks</a>\n'
    '      <a class="doxyyoda-btn doxyyoda-btn--ghost"'
    ' href="bench/">ASV Dashboard</a>\n'
    "    </div>\n"
    "  </div>\n"
    '  <div class="doxyyoda-hero__media">\n'
    '    <img src="gjq-hero.svg" alt="Gauss-Jacobi weight envelopes and '
    'O(n) vs SciPy O(n^2) scaling">\n'
    "  </div>\n"
    "</section>\n"
    '<div class="doxyyoda-metrics" aria-label="Headline performance metrics">\n'
    '  <div class="doxyyoda-metric">'
    '<div class="doxyyoda-metric__value">~131,000x</div>'
    '<div class="doxyyoda-metric__label">'
    "vs SciPy at n = 65,536 (0.90 ms vs 118 s)</div></div>\n"
    '  <div class="doxyyoda-metric">'
    '<div class="doxyyoda-metric__value">2.8e-16</div>'
    '<div class="doxyyoda-metric__label">'
    "Weight error vs 40-digit mpmath (n = 64)</div></div>\n"
    '  <div class="doxyyoda-metric">'
    '<div class="doxyyoda-metric__value">6.49 us</div>'
    '<div class="doxyyoda-metric__label">'
    "Python DLPack n = 64 (4.38 us in C11)</div></div>\n"
    '  <div class="doxyyoda-metric">'
    '<div class="doxyyoda-metric__value">4 ABIs</div>'
    '<div class="doxyyoda-metric__label">'
    "Fortran, C11, Python DLPack v1.0, Rust</div></div>\n"
    "</div>\n"
    "\\endhtmlonly\n"
)


def page_id_for(rel: PurePosixPath) -> str:
    """Map a path relative to docs/orgmode/ to a stable Doxygen page ID."""
    if rel == PurePosixPath("index.org"):
        return "guide"
    stem = rel.with_suffix("").as_posix()
    return re.sub(r"[^a-zA-Z0-9]+", "_", stem).strip("_")


def all_page_ids() -> set[str]:
    """Return every Doxygen page ID generated from docs/orgmode/."""
    return {
        page_id_for(PurePosixPath(p.relative_to(ORG).as_posix()))
        for p in ORG.rglob("*.org")
    }


def credits(prefix: str) -> str:
    """Render the TurtleTech footer credits HTML relative to Doxygen output."""
    template = (DOCS / "credits.html").read_text(encoding="utf-8")
    template = template.replace("@BADGES@", prefix + "badges/")
    return template.replace("@CITE@", prefix + "explanation_citation.html").replace(
        "@STATS@", prefix + "stats.html"
    )


def prepare_doxygen() -> None:
    """Inject Antics token and footer credits into unpacked doxyYoda templates."""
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
    reader = 'src="https://snapper.turtletech.us/sembr.js"'
    if header.count(reader) != 1:
        raise ValueError("Expected one Snapper reader in the doxyYoda header")
    # Doxygen hashes look like private path segments. Only the page's own
    # published address is public. The tracker still filters any suffix.
    page_tracker = TRACKER.replace("<script ", '<script data-site="@PAGE_URL@" ')
    patched_header = header.replace(tracker, page_tracker).replace(
        reader, reader + ' data-sembr-engine="wasm"'
    )
    if "<!-- doxyyoda:head-extra -->" in patched_header:
        patched_header = patched_header.replace(
            "<!-- doxyyoda:head-extra -->", HEAD_EXTRA, 1
        )
    if "<!-- doxyyoda:title-links -->" in patched_header:
        patched_header = patched_header.replace(
            "<!-- doxyyoda:title-links -->", TITLE_LINKS, 1
        )
    (theme / "gjq-header.html").write_text(patched_header, encoding="utf-8")
    (theme / "gjq-footer.html").write_text(
        footer[:start] + credits("$relpath^") + footer[end:], encoding="utf-8"
    )


def load_stats() -> dict[str, Any]:
    return json.loads((DOCS / "stats.json").read_text(encoding="utf-8"))


def usage_table(stats: dict[str, Any]) -> str:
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


def adoption_summary(stats: dict[str, Any], img_href: str) -> str:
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


def _read_org_header(src: Path) -> tuple[str, bool]:
    """Extract #+TITLE and whether TOC is enabled from an Org file."""
    title = src.stem
    want_toc = True
    for line in src.read_text(encoding="utf-8").splitlines():
        if line.startswith("#+TITLE:"):
            title = line.split(":", 1)[1].strip()
        elif line.startswith("#+OPTIONS:") and re.search(r"\btoc:nil\b", line):
            want_toc = False
    return title, want_toc


def _inlines_plain_text(inlines: list[dict[str, Any]]) -> str:
    """Extract plain text from Pandoc inline nodes for Doxygen @subpage labels."""
    out: list[str] = []
    for node in inlines:
        kind = node.get("t")
        val = node.get("c")
        if kind == "Str":
            out.append(val)
        elif kind in ("Space", "SoftBreak", "LineBreak"):
            out.append(" ")
        elif kind == "Code":
            out.append(val[1])
        elif kind in ("Emph", "Strong", "Strikeout", "Underline", "SmallCaps"):
            out.append(_inlines_plain_text(val))
        elif kind in ("Quoted", "Span", "Link"):
            out.append(_inlines_plain_text(val[1]))
        elif kind == "Math":
            out.append(val[1])
    return "".join(out).strip()


def _min_header_level(blocks: list[Any]) -> int | None:
    """Find the minimum Markdown heading level in a Pandoc block tree."""
    levels: list[int] = []

    def walk(node: Any) -> None:
        if isinstance(node, dict):
            if node.get("t") == "Header":
                levels.append(int(node["c"][0]))
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk(blocks)
    return min(levels) if levels else None


def _resolve_internal_target(
    src: Path, target: str, known_ids: set[str]
) -> tuple[str, str] | None:
    """Resolve an Org link target to ('page', page_id) or ('asset', filename)."""
    clean = target.strip().removeprefix("file:")
    if clean.startswith(SITE_URL):
        tail = clean[len(SITE_URL) :].lstrip("/")
        if tail in ("CITATION.cff", "refs.bib", "stats.json"):
            return ("asset", tail)
        if tail.endswith(".html"):
            pid = tail[:-5]
            if pid in known_ids:
                return ("page", pid)
        return None
    if re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*:", clean) or clean.startswith("#"):
        return None
    path_part = clean.split("#", 1)[0]
    if not path_part:
        return None
    resolved = (src.parent / path_part).resolve()
    if resolved.suffix == ".org":
        try:
            rel = PurePosixPath(resolved.relative_to(ORG.resolve()).as_posix())
            return ("page", page_id_for(rel))
        except ValueError:
            return None
    if resolved == (ROOT / "CITATION.cff").resolve():
        return ("asset", "CITATION.cff")
    if resolved == (DOCS / "refs.bib").resolve():
        return ("asset", "refs.bib")
    if resolved == (DOCS / "stats.json").resolve():
        return ("asset", "stats.json")
    return None


def _transform_ast(
    blocks: list[Any],
    src: Path,
    *,
    is_mainpage: bool,
    is_hub: bool,
    known_ids: set[str],
    stats: dict[str, Any] | None,
) -> list[Any]:
    """Rewrite Pandoc AST blocks for Doxygen Markdown + doxyYoda."""
    min_level = _min_header_level(blocks)
    header_shift = 0 if (is_mainpage or min_level is None) else (2 - min_level)
    seen_subpages: set[str] = set()

    def walk(node: Any, in_table: bool = False) -> Any:
        if isinstance(node, list):
            return [walk(item, in_table=in_table) for item in node]
        if not isinstance(node, dict) or "t" not in node:
            return node

        kind = node["t"]
        val = node.get("c")

        if kind == "Table":
            return {"t": kind, "c": walk(val, in_table=True)}

        if kind == "Header":
            level, attr, inlines = val
            new_level = max(2 if not is_mainpage else 1, min(6, level + header_shift))
            return {"t": "Header", "c": [new_level, attr, walk(inlines, in_table)]}

        if kind == "CodeBlock":
            (ident, classes, kvs), code = val
            new_classes = ["text" if cls == "example" else cls for cls in classes]
            return {"t": "CodeBlock", "c": [[ident, new_classes, kvs], code]}

        if kind == "Math":
            math_kind, tex = val
            tex_clean = tex.strip()
            if in_table:
                tex_clean = tex_clean.replace("|", r"\vert ")
            if math_kind["t"] == "DisplayMath":
                return {
                    "t": "RawInline",
                    "c": ["markdown", f"\n\\f[\n{tex_clean}\n\\f]\n"],
                }
            return {"t": "RawInline", "c": ["markdown", f"\\f${tex_clean}\\f$"]}

        if kind == "Str" and EXPONENT_RE.fullmatch(val):
            return {"t": "Span", "c": [["", ["nobreak"], []], [node]]}

        if kind == "RawBlock":
            fmt, raw = val
            if fmt == "html":
                html = raw
                if "<!-- usage-table -->" in html and stats is not None:
                    html = html.replace(
                        "<!-- usage-table -->",
                        usage_table(stats)
                        + adoption_summary(stats, "adoption_summary.svg"),
                    )
                return {
                    "t": "RawBlock",
                    "c": ["markdown", f"\\htmlonly\n{html.strip()}\n\\endhtmlonly"],
                }
            return node

        if kind == "Link":
            attr, inlines, (target, link_title) = val
            resolved = _resolve_internal_target(src, target, known_ids)
            if resolved is not None:
                res_kind, res_val = resolved
                if res_kind == "page":
                    if is_hub and res_val != "guide" and res_val not in seen_subpages:
                        seen_subpages.add(res_val)
                        label = _inlines_plain_text(inlines).replace('"', "'")
                        return {
                            "t": "RawInline",
                            "c": ["markdown", f'@subpage {res_val} "{label}"'],
                        }
                    return {
                        "t": "Link",
                        "c": [
                            attr,
                            walk(inlines, in_table),
                            [f"@ref {res_val}", link_title],
                        ],
                    }
                return {
                    "t": "Link",
                    "c": [attr, walk(inlines, in_table), [res_val, link_title]],
                }
            return {
                "t": "Link",
                "c": [attr, walk(inlines, in_table), [target, link_title]],
            }

        if val is None:
            return node
        return {"t": kind, "c": walk(val, in_table=in_table)}

    return walk(blocks)


def _pandoc_org_to_json(src: Path) -> dict[str, Any]:
    res = subprocess.run(
        ["pandoc", str(src), "-f", "org", "-t", "json"],
        check=True,
        capture_output=True,
        text=True,
        stdin=subprocess.DEVNULL,
        timeout=60,
    )
    return json.loads(res.stdout)


def _pandoc_json_to_gfm(ast: dict[str, Any]) -> str:
    res = subprocess.run(
        ["pandoc", "-f", "json", "-t", "gfm", "--wrap=none"],
        input=json.dumps(ast),
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    return res.stdout


def export_page(
    src: Path,
    dest: Path,
    *,
    page_id: str | None,
    is_mainpage: bool,
    known_ids: set[str],
    stats: dict[str, Any] | None,
) -> None:
    """Convert one Org file into a Doxygen-ready Markdown page."""
    ast = _pandoc_org_to_json(src)
    ast["meta"] = {}
    ast["blocks"] = _transform_ast(
        ast["blocks"],
        src,
        is_mainpage=is_mainpage,
        is_hub=(page_id == "guide"),
        known_ids=known_ids,
        stats=stats,
    )
    body = _pandoc_json_to_gfm(ast).strip()

    if is_mainpage:
        lines = body.splitlines()
        if lines and lines[0].startswith("# "):
            rest = "\n".join(lines[1:]).lstrip()
            content = (
                "# GaussJacobiQuad {#mainpage}\n\n" + MAINPAGE_HERO + "\n" + rest + "\n"
            )
        else:
            content = MAINPAGE_HERO + "\n" + body + "\n"
    else:
        title, want_toc = _read_org_header(src)
        header = f"# {title} {{#{page_id}}}\n\n"
        if want_toc:
            header += "[TOC]\n\n"
        content = header + body + "\n"

    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(content, encoding="utf-8")


def main() -> int:
    if not shutil.which("pandoc"):
        print("error: pandoc is required to export orgmode docs", file=sys.stderr)
        return 1

    prepare_doxygen()
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True, exist_ok=True)

    known_ids = all_page_ids()
    stats = load_stats()

    readme_org = ROOT / "README.org"
    if readme_org.is_file():
        print("  org -> doxygen mainpage.md (README.org)", flush=True)
        export_page(
            readme_org,
            OUT / "mainpage.md",
            page_id=None,
            is_mainpage=True,
            known_ids=known_ids,
            stats=None,
        )

    org_files = sorted(ORG.rglob("*.org"))
    print(f"==> Exporting {len(org_files)} org files -> {OUT}", flush=True)
    for src in org_files:
        rel = PurePosixPath(src.relative_to(ORG).as_posix())
        pid = page_id_for(rel)
        dest = OUT / f"{pid}.md"
        print(f"  {rel} -> {dest.name} (#{pid})", flush=True)
        export_page(
            src,
            dest,
            page_id=pid,
            is_mainpage=False,
            known_ids=known_ids,
            stats=stats if rel == PurePosixPath("stats.org") else None,
        )

    print(f"==> Doxygen Markdown pages ready: {OUT}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
