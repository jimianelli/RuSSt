#!/bin/sh
# Optional networked reference run; downloads remain inside this project.
set -eu
cd "$(dirname "$0")/.."
case $(uname -sm) in 'Darwin arm64') ;; *) echo 'This pinned executable is macOS arm64 only.' >&2; exit 1;; esac
mkdir -p .local/ss3/Simple
base=https://raw.githubusercontent.com/nmfs-ost/ss3-test-models/236171c9bc084a4e380731ca446fc9220f5c8a46
for name in starter.ss control.ss data.ss forecast.ss ss3.par; do
  curl -fsSL "$base/models/Simple/$name" -o ".local/ss3/Simple/$name"
done
curl -fsSL https://github.com/nmfs-ost/ss3-source-code/releases/download/v3.30.26/ss3_osx_arm64 -o .local/ss3/ss3
(cd .local/ss3 && shasum -a 256 -c ../../docs/ss3-sha256.txt)
chmod +x .local/ss3/ss3
(cd .local/ss3/Simple && ../ss3 -nohess -stopph 0 > run.log 2>&1)
R_LIBS="$PWD/.local/library${R_LIBS:+:$R_LIBS}" Rscript scripts/compare-ss3.R
