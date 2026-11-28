#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
# Export the previous local checkpoint without checking out or modifying it.
# Only the project-local R library is installed; no system tools are installed.
mkdir -p .local/performance-baseline-source .local/performance-baseline-library
# Only package code, help and license are needed for this isolated benchmark.
# Omit documentation, tests and public fixtures; none supplies cod input/state.
git archive 6f49549 DESCRIPTION NAMESPACE NEWS.md R man src configure cleanup inst/ADMB-LICENSE.txt | tar -xf - -C .local/performance-baseline-source
R CMD INSTALL --preclean --library=.local/performance-baseline-library .local/performance-baseline-source
