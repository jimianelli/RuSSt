#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 scripts/stage-halibut.py "$@"
Rscript scripts/profile-halibut.R
Rscript scripts/prepare-halibut-blocks.R
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
run=.local/external/iphc-2019-cw-long/fit-qblocks-ss3
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess -stopph 0 > initial.log 2>&1)
cp "$run/ss3.par" "$run/initial.par"
cp "$run/Report.sso" "$run/initial-Report.sso"
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess -stopph 1 > fit.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut-rust-fit.R
