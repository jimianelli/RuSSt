#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
case $(uname -sm) in 'Darwin arm64') ;; *) echo 'Pinned executable requires macOS arm64.' >&2; exit 1;; esac
mkdir -p .local/ss3/BHFit
if [ ! -f .local/ss3/ss3 ]; then
  curl -fsSL https://github.com/nmfs-ost/ss3-source-code/releases/download/v3.30.26/ss3_osx_arm64 -o .local/ss3/ss3
fi
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
(cd inst/extdata/ss3-bh-fit && shasum -a 256 -c ../../../docs/ss3-bh-fit-sha256.txt)
chmod +x .local/ss3/ss3
cp inst/extdata/ss3-bh-fit/*.ss .local/ss3/BHFit/
# SS3 can return zero even for an input error: reject stale reports explicitly.
rm -f .local/ss3/BHFit/Report.sso
(cd .local/ss3/BHFit && ../ss3 -nohess > run.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-ss3-bh-fit.R "$@"
