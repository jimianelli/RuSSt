from pathlib import Path
import shutil,hashlib,json,argparse
parser=argparse.ArgumentParser(description="Stage the authorized local IPHC 2019 coastwide-long bundle without editing it.")
parser.add_argument("--source",type=Path,default=Path.home()/"Library/CloudStorage/OneDrive-Personal/ABM/IPHC Stock Assessments Dec 2019/coastwide long")
args=parser.parse_args()
repository=Path(__file__).resolve().parents[1]
src=args.source.resolve()
assert src.is_dir(), f"Missing source model: {src}"
root=repository/'.local/external/iphc-2019-cw-long';original=root/'original';run=root/'run-v3.30.26'
original.mkdir(parents=True,exist_ok=True);run.mkdir(exist_ok=True)
rows=[]
for name in ['starter.ss','halibut.dat','halibut.ctl','forecast.ss','wtatage.ss','ss.par','Report.sso','control.ss_new','data.ss_new']:
 a=src/name;b=original/name
 if b.exists():assert a.read_bytes()==b.read_bytes()
 else:shutil.copy2(a,b)
 rows.append(dict(name=name,bytes=b.stat().st_size,sha256=hashlib.sha256(b.read_bytes()).hexdigest()))
 if name in ['starter.ss','halibut.dat','halibut.ctl','forecast.ss','wtatage.ss']:shutil.copy2(b,run/name)
(root/'manifest.json').write_text(json.dumps(dict(source=str(src),archived_version='3.30.14.05',files=rows),indent=2)+'\n')
print('Verified nine isolated source copies; original folder unchanged.')
