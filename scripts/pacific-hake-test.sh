#!/bin/sh
# Stage and run the pinned public 2025 Pacific hake assessment locally.
set -eu
cd "$(dirname "$0")/.."

hessian=no
case "$#:${1-}" in
  0:) ;;
  1:--hessian) hessian=yes ;;
  *) echo 'Usage: sh scripts/pacific-hake-test.sh [--hessian]' >&2; exit 2 ;;
esac
case "$(uname -sm)" in
  'Darwin arm64') ;;
  *) echo 'The pinned SS3 executable requires macOS arm64.' >&2; exit 1 ;;
esac

case_dir=${RUSST_HAKE_DIR:-"$PWD/.local/external/pacific-hake-2025"}
mkdir -p "$case_dir"
case_dir=$(cd "$case_dir" && pwd -P)
original="$case_dir/original"
revision=121df720f423df04fdf74a1c5aa6ad8b5807bece
expected_version=3.30.26.00
source_url="https://raw.githubusercontent.com/pacific-hake/hake-assessment/$revision"
inputs='starter.ss hake_data.ss hake_control.ss forecast.ss wtatage.ss'
scratch=
trap 'if [ -n "$scratch" ]; then rm -rf "$scratch"; fi' EXIT
trap 'exit 1' HUP INT TERM

input_hashes() {
  cat <<'EOF'
57cb0d5b0c413dee6ee262f1c50aabad9d1efe5eb109f060eafaeee39a1ee9a0  starter.ss
79b706b21f259939e3464c0deaadb31c6d7dfd1a365ac0209a43b2f5275d6f16  hake_data.ss
4e44b8750bfc4ff2a4dc94e62adbcb7c36339bcdd3c2f465267215cbb1e04cb7  hake_control.ss
f08a50c2ceaebd91c88d6075c14c6cea545f5615119ab21f35665a3cdff1b8cf  forecast.ss
44e25ae0fb016199a27d9f821808c43292a72e06c367bb15ed9d06ecd418448f  wtatage.ss
EOF
}

verify_inputs() {
  (cd "$1" && input_hashes | shasum -a 256 --status -c)
}

verify_original() {
  verify_inputs "$1" &&
    (cd "$1" && printf '%s\n' 'ac313e30e25f4884bc28920c101ea5f69ef924904c5e704f3e37f45f26460f71  LICENSE' |
      shasum -a 256 --status -c)
}

if [ ! -e "$original" ] && [ ! -L "$original" ]; then
  scratch=$(mktemp -d "$case_dir/.original.XXXXXXXX")
  curl -fsSL "$source_url/LICENSE" -o "$scratch/LICENSE"
  for name in $inputs; do
    curl -fsSL "$source_url/models/2025/$name" -o "$scratch/$name"
  done
  verify_original "$scratch"
  printf 'source_file,git_blob_sha1,sha256\n' > "$scratch/manifest.csv"
  for name in $inputs; do
    hash=$(shasum -a 256 "$scratch/$name" | cut -d ' ' -f 1)
    printf '%s,%s,%s\n' "$name" "$(git hash-object "$scratch/$name")" "$hash" >> "$scratch/manifest.csv"
  done
  mv "$scratch" "$original"
  scratch=
fi
if ! verify_original "$original"; then
  echo "Pinned input or license checksum mismatch in $original. Use a fresh RUSST_HAKE_DIR." >&2
  exit 1
fi

executable="$PWD/.local/ss3/ss3"
executable_hash=$(awk '$2 == "ss3" { print $1 }' docs/ss3-binary-sha256.txt)
if [ ! -e "$executable" ] && [ ! -L "$executable" ]; then
  mkdir -p "$(dirname "$executable")"
  scratch=$(mktemp -d "$(dirname "$executable")/.download.XXXXXXXX")
  curl -fsSL https://github.com/nmfs-ost/ss3-source-code/releases/download/v3.30.26/ss3_osx_arm64 \
    -o "$scratch/ss3"
  (cd "$scratch" && printf '%s  ss3\n' "$executable_hash" | shasum -a 256 -c)
  chmod +x "$scratch/ss3"
  mv -n "$scratch/ss3" "$executable"
  rm -f "$scratch/ss3"
  rmdir "$scratch"
  scratch=
fi
if [ ! -x "$executable" ] ||
   ! (cd "$(dirname "$executable")" && printf '%s  ss3\n' "$executable_hash" | shasum -a 256 --status -c); then
  echo "Pinned SS3 is missing, non-executable or has a checksum mismatch at $executable." >&2
  exit 1
fi

verify_run() {
  directory=$1
  mode=$2
  verify_inputs "$directory" &&
    grep -Fq "#V$expected_version;" "$directory/Report.sso" &&
    grep -Fqx 'Start_parm_values_from_control_file' "$directory/Report.sso" &&
    grep -Fq 'Run has completed' "$directory/run.log" &&
    test -s "$directory/ss3.par" &&
    grep -Eq '^real [0-9]+(\.[0-9]+)?$' "$directory/time.txt" &&
    test -s "$directory/warning.sso" || return 1
  if [ "$mode" = fit-hessian ]; then
    grep -Eq '^Hessian: [^ ]+ is ln\(determinant\)\.$' "$directory/Report.sso" &&
      test -s "$directory/covar.sso" || return 1
  else
    grep -Fqx 'Hessian: Not requested.' "$directory/Report.sso" || return 1
  fi
  if [ "$mode" = initial ]; then
    grep -Fq 'Number of parameters = 1 ' "$directory/ss3.par"
  else
    grep -Fq 'Number of parameters = 263 ' "$directory/ss3.par"
  fi
}

run_case() {
  name=$1
  shift
  target="$case_dir/$name"
  if [ ! -e "$target" ] && [ ! -L "$target" ]; then
    scratch=$(mktemp -d "$case_dir/.$name.XXXXXXXX")
    for name_in in $inputs LICENSE; do cp "$original/$name_in" "$scratch/$name_in"; done
    if ! (cd "$scratch" && /usr/bin/time -p "$executable" "$@" > run.log 2> time.txt) ||
       ! verify_run "$scratch" "$name"; then
      echo "SS3 $name failed. Logs and inputs are in $scratch." >&2
      scratch=
      exit 1
    fi
    mv "$scratch" "$target"
    scratch=
  elif ! verify_run "$target" "$name"; then
    echo "Existing $name output failed validation at $target. Use a fresh RUSST_HAKE_DIR." >&2
    exit 1
  fi
}

summarize() (
  cd "$case_dir/$1"
  printf '%s,%s,%s,%s,' "$1" "$expected_version" "$revision" "$executable_hash"
  awk 'NR == 1 { printf "%s,%s,%s,", $6, $11, $16 }' ss3.par
  awk '/^Final_phase:/ { phase = $2 }
       /^N_iterations:/ { iterations = $2 }
       END { printf "%s,%s,", phase, iterations }' Report.sso
  awk '/^real / { printf "%s,", $2 }' time.txt
  awk '/^Hessian:/ { if ($2 != "Not") printf "%s", $2; printf "," }' Report.sso
  awk '/^Warning [0-9]+/ { warning++ }
       /^Note [0-9]+/ { note++ }
       END { printf "%d,%d\n", warning, note }' warning.sso
)

run_case initial -nohess -stopph 0
run_case fit -nohess
if [ "$hessian" = yes ]; then run_case fit-hessian; fi

scratch=$(mktemp -d "$case_dir/.summary.XXXXXXXX")
{
  printf '%s\n' 'run,version,input_commit,executable_sha256,parameters,objective,max_gradient,phase,reported_iterations,wall_seconds,hessian_logdet,warnings,notes'
  summarize initial
  summarize fit
  if [ -d "$case_dir/fit-hessian" ]; then
    verify_run "$case_dir/fit-hessian" fit-hessian
    summarize fit-hessian
  fi
} > "$scratch/ss3-summary.csv"
mv "$scratch/ss3-summary.csv" "$case_dir/ss3-summary.csv"
rmdir "$scratch"
scratch=
cat "$case_dir/ss3-summary.csv"
