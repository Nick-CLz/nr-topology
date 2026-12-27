#!/bin/sh
# Typeset paper/<name>.tex to HTML and PDF without TeX, with the KaTeX copy of an installed editor and Google Chrome.
#   sh code/make_pdf.sh <katex dist folder> <paper.tex> <output folder>
# The LaTeX file is the reference version; this is only a reading copy.
set -e
KATEX="$1"; TEX="$2"; OUT="$3"; NAME=$(basename "$TEX" .tex); HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd); TMPP=$(mktemp -d)
node "$HERE/render_paper.js" "$KATEX" "$TEX" "$OUT/$NAME.html"
rm -f "$OUT/$NAME.pdf"
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless=new --disable-gpu --no-first-run --user-data-dir="$TMPP/profile" \
  --no-pdf-header-footer --generate-pdf-document-outline --print-to-pdf="$OUT/$NAME.pdf" "file://$OUT/$NAME.html" > "$TMPP/log" 2>&1 || { echo "browser exit code $?"; tail -5 "$TMPP/log"; }
[ -s "$OUT/$NAME.pdf" ] || { echo "no PDF was written"; exit 1; }
rm -rf "$TMPP" 2>/dev/null || echo "note: temporary folder $TMPP could not be removed completely"
ls -la "$OUT/$NAME.pdf"
