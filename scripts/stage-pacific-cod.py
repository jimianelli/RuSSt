"""Stage the user's cod inputs privately; never run SS3 in Downloads."""
import csv
import hashlib
from pathlib import Path
import shutil
import sys

root = Path(__file__).resolve().parents[1]
source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.home() / 'Downloads/ebspcod'
destination = root / '.local/external/ebspcod/original'
manifest = list(csv.DictReader((root / 'docs/pacific-cod-manifest.csv').open()))
for row in manifest:
    path = source / row['file']
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != row['sha256']:
        raise SystemExit(f'Input revision changed: {path}; expected {row["sha256"]}, got {digest}')
destination.mkdir(parents=True, exist_ok=True)
for row in manifest:
    shutil.copy2(source / row['file'], destination / row['file'])
print(f'Staged {len(manifest)} verified files in {destination}')
