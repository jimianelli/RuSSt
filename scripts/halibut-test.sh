#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 scripts/stage-halibut.py "$@"
Rscript scripts/profile-halibut.R
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
# Run only in the isolated copy; SS3 can exit zero after an input error.
rm -f .local/external/iphc-2019-cw-long/run-v3.30.26/Report.sso
(cd .local/external/iphc-2019-cw-long/run-v3.30.26 && ../../../ss3/ss3 -nohess -stopph 0 > run.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut.R
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut-pope.R
