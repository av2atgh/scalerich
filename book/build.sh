#!/bin/sh
# Build the book: pdflatex + bibtex + makeindex.
set -e
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode main >/dev/null
bibtex main >/dev/null || true
makeindex -q main.idx >/dev/null 2>&1 || true
pdflatex -interaction=nonstopmode main >/dev/null
pdflatex -interaction=nonstopmode main >/dev/null
grep -E "^!|undefined|Overfull" main.log || true
pdfinfo main.pdf | grep -E "Pages|Page size"
