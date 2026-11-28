#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if ! command -v cargo >/dev/null 2>&1; then
  for candidate in "$HOME"/.rustup/toolchains/stable-*/bin/cargo; do
    if [ -x "$candidate" ]; then PATH="$(dirname "$candidate"):$PATH"; export PATH; break; fi
  done
fi
python3 scripts/generate-cod-ad.py --check
mkdir -p .local/library
cargo test --manifest-path src/rust/Cargo.toml --offline --locked
R CMD INSTALL --preclean --library=.local/library .
NOT_CRAN=true R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript -e 'library(RuSSt); testthat::test_dir("tests/testthat", stop_on_failure=TRUE)'
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript inst/examples/simple.R
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript inst/examples/recruitment.R
