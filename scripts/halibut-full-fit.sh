#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
sh scripts/halibut-test.sh "$@"
root=.local/external/iphc-2019-cw-long
run="$root/fit-full-ss3"
mkdir -p "$run"
for name in starter.ss halibut.dat halibut.ctl forecast.ss wtatage.ss; do
  cp "$root/original/$name" "$run/$name"
done
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess > run.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/fit-halibut-native.R
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/prepare-halibut-native-replay.R
run="$root/native-point-ss3"
rm -f "$run/Report.sso"
(cd "$run" && ../../../ss3/ss3 -nohess -stopph 0 > run.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut-integrated.R
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/check-halibut-gradient.R
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-halibut-full-fit.R
