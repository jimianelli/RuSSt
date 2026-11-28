#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
# Export the previous local checkpoint without checking out or modifying it.
# Only the project-local R library is installed; no system tools are installed.
case "${1:-cache}" in
  cache) revision=6f49549; library=.local/performance-baseline-library ;;
  annual) revision=be82a85; library=.local/before-causal-library ;;
  composition) revision=3a7761c; library=.local/before-composition-library ;;
  probes) revision=3a7761c; library=.local/probe-only-library ;;
  *) printf '%s\n' 'Usage: prepare-pacific-cod-performance-baseline.sh [cache|annual|composition|probes]' >&2; exit 2 ;;
esac
mkdir -p "$library"
source_dir=$(mktemp -d ".local/cod-baseline-${revision}.XXXXXX")
trap 'rm -r "$source_dir"' EXIT
# Export only package code, help and license.
git archive "$revision" DESCRIPTION NAMESPACE NEWS.md R man src configure cleanup inst/ADMB-LICENSE.txt > "$source_dir/package.tar"
tar -xf "$source_dir/package.tar" -C "$source_dir"
rm "$source_dir/package.tar"
if [ "${1:-cache}" = probes ]; then
  cp R/cod-fit.R "$source_dir/R/"
  cp man/fit_pacific_cod.Rd "$source_dir/man/"
  cp src/rust/src/cod_fit.rs "$source_dir/src/rust/src/"
fi
R CMD INSTALL --preclean --library="$library" "$source_dir"
