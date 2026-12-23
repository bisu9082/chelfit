#!/bin/bash
cd /home/claude/chelfit-repo/manuscript
{ cat preamble.tex; cat titleblock.tex; cat body.tex; cat figures.tex; cat tail.tex; } > main.tex
for i in 1 2; do pdflatex -interaction=nonstopmode main >/dev/null 2>&1; done
bibtex main >/dev/null 2>&1
for i in 1 2; do pdflatex -interaction=nonstopmode main >/dev/null 2>&1; done
ERR=$(grep -cE "^!" main.log || true)
echo "LaTeX errors: $ERR"; [ "$ERR" -gt 0 ] && grep -E "^!" main.log | head -5
echo "pages: $(pdfinfo main.pdf 2>/dev/null | awk '/^Pages/{print $2}')"
echo "refs:  $(grep -c '^\\bibitem' main.bbl 2>/dev/null)"
echo "undefined citations: $(grep -c 'Citation.*undefined' main.log)"
