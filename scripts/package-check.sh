#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
# R CMD build copies before applying .Rbuildignore. Stage only repository files
# to avoid copying ignored Cargo targets, local runs and previous check trees.
python3 - <<'PY'
from pathlib import Path
import shutil
import re
import subprocess
root = Path.cwd()
stage = root / '.local/package-source/RuSSt'
if stage.exists():
    shutil.rmtree(stage)
stage.mkdir(parents=True)
ignored = [re.compile(x) for x in (root / '.Rbuildignore').read_text().splitlines() if x]
files = subprocess.check_output(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'])
for raw in files.split(b'\0'):
    if not raw:
        continue
    relative = Path(raw.decode())
    prefixes = ['/'.join(relative.parts[:i]) for i in range(1, len(relative.parts) + 1)]
    if any(pattern.search(prefix) for pattern in ignored for prefix in prefixes):
        continue
    source = root / relative
    if not source.is_file():
        continue
    target = stage / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
PY
(cd .local/package-source && R CMD build --no-build-vignettes --no-manual RuSSt)
mkdir -p .local/package-check
R CMD check --no-manual --output=.local/package-check .local/package-source/RuSSt_0.0.1.tar.gz
