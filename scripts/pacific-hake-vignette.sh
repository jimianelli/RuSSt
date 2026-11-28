#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
sh scripts/pacific-hake-test.sh --hessian
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}"
export R_LIBS
for comparison in replay hybrid indices; do
  Rscript --vanilla "scripts/compare-pacific-hake-$comparison.R"
done
mkdir -p .local/reports
quarto render docs/pacific-hake-vignette.qmd
mv docs/pacific-hake-vignette.html .local/reports/pacific-hake-vignette.html
printf '%s\n' "Vignette: $PWD/.local/reports/pacific-hake-vignette.html"
