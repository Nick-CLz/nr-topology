#!/bin/sh
# Typeset paper/<name>.tex to HTML and PDF without TeX, with the KaTeX copy of an installed editor and Google Chrome.
#   sh code/make_pdf.sh <katex dist folder> <paper.tex> <output folder>
# The LaTeX file is the reference version; this is only a reading copy.
set -e
KATEX="$1"; TEX="$2"; OUT="$3"; NAME=$(basename "$TEX" .tex); HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd); TMPP=$(mktemp -d)
node "$HERE/render_paper.js" "$KATEX" "$TEX" "$OUT/$NAME.html"
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=new --disable-gpu --no-first-run --user-data-dir="$TMPP" --no-pdf-header-footer --print-to-pdf="$OUT/$NAME.pdf" "file://$OUT/$NAME.html" 2>/dev/null
rm -rf "$TMPP"; ls -la "$OUT/$NAME.pdf"
