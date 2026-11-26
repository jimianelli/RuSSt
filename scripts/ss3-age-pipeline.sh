#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
case $(uname -sm) in 'Darwin arm64') ;; *) echo 'Pinned executable requires macOS arm64.' >&2; exit 1;; esac
mkdir -p .local/ss3/AgePipeline
if [ ! -f .local/ss3/ss3 ]; then
  curl -fsSL https://github.com/nmfs-ost/ss3-source-code/releases/download/v3.30.26/ss3_osx_arm64 -o .local/ss3/ss3
fi
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
(cd inst/extdata/ss3-age-pipeline && shasum -a 256 -c ../../../docs/ss3-age-pipeline-sha256.txt)
chmod +x .local/ss3/ss3
for name in bins error add n_scale n_floor lambda; do
  mkdir -p ".local/ss3/AgePipeline/$name"
  cp "inst/extdata/ss3-age-pipeline/$name/"*.ss ".local/ss3/AgePipeline/$name/"
  rm -f ".local/ss3/AgePipeline/$name/Report.sso"
  (cd ".local/ss3/AgePipeline/$name" && ../../ss3 -nohess -stopph 0 >run.log 2>&1)
done
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-ss3-age-pipeline.R "$@"
