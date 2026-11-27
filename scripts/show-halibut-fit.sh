#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
# Use the actual installed native fit and keep detailed assessment outputs private.
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/fit-halibut-native.R
mkdir -p .local/reports
quarto render docs/halibut-fit-details.qmd
mv docs/halibut-fit-details.html .local/reports/halibut-fit-details.html
printf '%s\n' "Detailed report: $PWD/.local/reports/halibut-fit-details.html"
