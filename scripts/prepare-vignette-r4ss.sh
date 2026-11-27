#!/bin/sh
# Optional, project-local report reader; leaves global R libraries unchanged.
set -eu
cd "$(dirname "$0")/.."
revision=c5d7e20b484b91f3080eeb9d9cddc0127948b460
mkdir -p .local/r4ss-vignette-library
curl --fail --location --silent --show-error \
  "https://api.github.com/repos/r4ss/r4ss/tarball/$revision" \
  -o .local/r4ss-vignette.tar.gz
R CMD INSTALL --library=.local/r4ss-vignette-library .local/r4ss-vignette.tar.gz
