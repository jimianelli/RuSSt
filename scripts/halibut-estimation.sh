#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
full=0
if [ "${1:-}" = --full-ss3 ]; then full=1; shift; fi
python3 scripts/stage-halibut.py "$@"
Rscript scripts/profile-halibut.R
Rscript scripts/prepare-halibut-estimation.R
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-binary-sha256.txt)
run=.local/external/iphc-2019-cw-long/fit-q-ss3
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess -stopph 0 > initial.log 2>&1)
cp "$run/ss3.par" "$run/initial.par"
cp "$run/Report.sso" "$run/initial-Report.sso"
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess -stopph 1 > fit.log 2>&1)
if [ "$full" = 1 ]; then
  full_run=.local/external/iphc-2019-cw-long/fit-full-ss3
  mkdir -p "$full_run"
  for name in starter.ss halibut.dat halibut.ctl forecast.ss wtatage.ss; do
    cp ".local/external/iphc-2019-cw-long/original/$name" "$full_run/$name"
  done
  rm -f "$full_run/Report.sso"
  (cd "$full_run" && ../../../ss3/ss3 -nohess > run.log 2>&1)
fi
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut-estimation.R
