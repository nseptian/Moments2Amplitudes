#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DOCS_DIR="${REPO_ROOT}/docs"
TEX_FILE="moments2amplitudes_technical_notes.tex"
BASENAME="${TEX_FILE%.tex}"

KEEP_AUX=false
if [[ "${1:-}" == "--keep-aux" ]]; then
    KEEP_AUX=true
fi

if ! command -v pdflatex >/dev/null 2>&1; then
    echo "Error: pdflatex not found in PATH." >&2
    exit 1
fi

cd "${DOCS_DIR}"

# Run twice so TOC and cross-references resolve
pdflatex -interaction=nonstopmode "${TEX_FILE}" >/dev/null
pdflatex -interaction=nonstopmode "${TEX_FILE}" | tail -n 5

if [[ "${KEEP_AUX}" == false ]]; then
    rm -f "${BASENAME}.aux" "${BASENAME}.log" "${BASENAME}.out" "${BASENAME}.toc"
fi

echo "Compiled ${DOCS_DIR}/${BASENAME}.pdf"
