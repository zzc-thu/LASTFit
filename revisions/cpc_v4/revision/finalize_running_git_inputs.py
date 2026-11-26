"""Refresh changed immutable inputs after the initial large snapshot copy."""
from pathlib import Path
import json,hashlib,shutil,datetime
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';D=G/'revisions/cpc_v4'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def cp(p,q):
 q.parent.mkdir(parents=True,exist_ok=True)
 if not q.exists() or sha(p)!=sha(q):shutil.copy2(p,q)
 assert sha(p)==sha(q)
def main():
 for p in (R/'revision').iterdir():
  if p.is_file() and not p.name.endswith('~') and not p.name.startswith('external_job_pause') and p.name!='git_sync_completed.json':cp(p,D/p.relative_to(R))
 for rel in ['AGENTS.md','README.md']:cp(R/rel,D/rel)
 O=R/'Long_Calculation_Cases/Optimized_20261126'
 for root in O.iterdir():
  if root.is_file():cp(root,D/root.relative_to(R));continue
  if root.name=='shared':cp(root/'source.zip',D/(root/'source.zip').relative_to(R));continue
  if not (root/'case.json').exists():continue
  for p in root.rglob('*'):
   if p.is_file() and 'jobs' not in p.relative_to(root).parts and '__pycache__' not in p.parts:cp(p,D/p.relative_to(R))
 # Save a clearly dated progress snapshot without reading mutable native files.
 p=R/'results/cylinder_grid_convergence_20261126/progress.json';progress=json.loads(p.read_text(encoding='utf8'))
 (D/'CYLINDER_PROGRESS_SNAPSHOT.json').write_text(json.dumps(dict(captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),live_monitoring=False,progress=progress),ensure_ascii=False,indent=2),encoding='utf8')
 attr=G/'.gitattributes';s=attr.read_text(encoding='utf8')
 if 'docs/** -text' not in s:attr.write_text(s+'\ndocs/** -text\n',encoding='utf8',newline='\n')
 files={p.relative_to(G).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for top in ['src','tests','tools','docs','verification','revisions'] if (G/top).exists() for p in (G/top).rglob('*') if p.is_file() and p.name!='SYNC_SHA256.json' and '__pycache__' not in p.parts and not p.name.endswith('~')}
 assert not [p for p,v in files.items() if v['bytes']>=100_000_000]
 metadata=json.loads((G/'verification/cpc_v4/SYNC_SHA256.json').read_text(encoding='utf8'));metadata['files']=files;metadata['last_input_refresh_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
 (G/'verification/cpc_v4/SYNC_SHA256.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps(dict(files=len(files),logical_MB=round(sum(v['bytes'] for v in files.values())/1e6,1)),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
