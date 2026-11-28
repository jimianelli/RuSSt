#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
/usr/bin/python3 scripts/stage-pacific-cod.py "$@"
Rscript scripts/prepare-pacific-cod.R
run=.local/external/ebspcod/initial
(cd "$run" && ./ss3 -nohess -stopph 0 > run.log 2>&1)
run=.local/external/ebspcod/full-ss3
(cd "$run" && ./ss3 -nohess > run.log 2>&1)
Rscript scripts/prepare-pacific-cod-conditional.R
run=.local/external/ebspcod/conditional-ss3
(cd "$run" && ./ss3 -nohess > run.log 2>&1)
Rscript scripts/prepare-pacific-cod-compositions.R
Rscript scripts/pacific-cod-analysis.R
Rscript scripts/pacific-cod-objective.R
