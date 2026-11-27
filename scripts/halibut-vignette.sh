#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p .local/reports
quarto render docs/halibut-vignette.qmd
mv docs/halibut-vignette.html .local/reports/halibut-vignette.html
printf '%s\n' "Vignette: $PWD/.local/reports/halibut-vignette.html"
