#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
# Explicitly refresh reference results with pacific-cod-test.sh when needed.
mkdir -p .local/reports
quarto render docs/pacific-cod-vignette.qmd
mv docs/pacific-cod-vignette.html .local/reports/pacific-cod-vignette.html
printf '%s\n' "Vignette: $PWD/.local/reports/pacific-cod-vignette.html"
