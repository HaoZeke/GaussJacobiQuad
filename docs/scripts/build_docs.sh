#!/usr/bin/env bash
# Build unified GaussJacobiQuad documentation (Orgmode -> Doxygen Markdown -> doxyYoda HTML).
#
# GJP_DOCS_SKIP_DOXYGEN=1 -- export Doxygen Markdown only (skip doxygen + post-assets).
# GJP_DOCS_ASV_HTML=<dir> -- optional prebuilt asv-tachyon HTML dir copied into html/bench/.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"

python3 "$ROOT/docs/scripts/export_doxygen_pages.py"

if [[ "${GJP_DOCS_SKIP_DOXYGEN:-0}" == "1" ]]; then
  echo "==> skip doxygen (GJP_DOCS_SKIP_DOXYGEN=1)"
elif command -v doxygen >/dev/null 2>&1; then
  if [[ ! -f "$ROOT/apidocs/doxyYoda/html/gjq-header.html" ]]; then
    echo "error: doxyYoda theme not found under apidocs/doxyYoda/" >&2
    echo "hint: unpack doxyYoda_0.4.0.tar.gz into apidocs/ first" >&2
    exit 1
  fi
  echo "==> Doxygen + doxyYoda -> html/"
  (cd "$ROOT" && doxygen apidocs/Doxygen-GaussJacobiQuad.cfg)
  if [[ -d "$ROOT/apidocs/doxyYoda/fonts" ]]; then
    mkdir -p "$ROOT/html/fonts"
    cp -a "$ROOT/apidocs/doxyYoda/fonts/." "$ROOT/html/fonts/"
  fi
  cp "$ROOT/CITATION.cff" "$ROOT/html/CITATION.cff"
  cp "$ROOT/docs/assets/reading.css" "$ROOT/html/reading.css"
  mkdir -p "$ROOT/html/badges"
  cp -a "$ROOT/docs/badges/." "$ROOT/html/badges/"
  if [[ -f "$ROOT/docs/assets/favicon.svg" ]]; then
    cp "$ROOT/docs/assets/favicon.svg" "$ROOT/html/favicon.svg"
  fi
  if [[ -f "$ROOT/docs/assets/favicon.ico" ]]; then
    cp "$ROOT/docs/assets/favicon.ico" "$ROOT/html/favicon.ico"
  fi
  if [[ -f "$ROOT/docs/assets/gjq-hero.svg" ]]; then
    cp "$ROOT/docs/assets/gjq-hero.svg" "$ROOT/html/gjq-hero.svg"
  fi
  if [[ -f "$ROOT/docs/assets/og-card.png" ]]; then
    cp "$ROOT/docs/assets/og-card.png" "$ROOT/html/og-card.png"
  fi
  if [[ -f "$ROOT/docs/assets/apple-touch-icon.png" ]]; then
    cp "$ROOT/docs/assets/apple-touch-icon.png" "$ROOT/html/apple-touch-icon.png"
  fi
  if [[ -f "$ROOT/docs/assets/favicon-48x48.png" ]]; then
    cp "$ROOT/docs/assets/favicon-48x48.png" "$ROOT/html/favicon-48x48.png"
  fi
  if [[ -f "$ROOT/docs/build/meerkat/adoption_summary.svg" ]]; then
    cp "$ROOT/docs/build/meerkat/adoption_summary.svg" "$ROOT/html/adoption_summary.svg"
  fi
  ASV_SRC="${GJP_DOCS_ASV_HTML:-}"
  if [[ -z "$ASV_SRC" && -f "$ROOT/.asv/html/index.html" ]]; then
    ASV_SRC="$ROOT/.asv/html"
  fi
  if [[ -n "$ASV_SRC" && -d "$ASV_SRC" ]]; then
    rm -rf "$ROOT/html/bench"
    mkdir -p "$ROOT/html/bench"
    cp -a "$ASV_SRC/." "$ROOT/html/bench/"
    echo "==> Bundled asv-tachyon dashboard -> html/bench/index.html"
  fi
  python3 "$ROOT/docs/scripts/build_site_index.py" --output-dir "$ROOT/html"
  echo "==> Unified docs -> html/index.html"
else
  echo "==> skip doxygen (not installed); Markdown exported to docs/build/doxygen/"
fi
echo "BUILD_DOCS_OK"
