#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if ! command -v cargo >/dev/null 2>&1; then
  for candidate in "$HOME"/.rustup/toolchains/stable-*/bin/cargo; do
    if [ -x "$candidate" ]; then PATH="$(dirname "$candidate"):$PATH"; export PATH; break; fi
  done
fi
# No downloads or package/system installation; run checks and replay first.
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
(cd inst/extdata/ss3-recruitment-fit && shasum -a 256 -c ../../../docs/ss3-recruitment-fit-sha256.txt)
cargo build --manifest-path src/rust/Cargo.toml --release --offline --locked --example benchmark
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/benchmark-recruitment.R
