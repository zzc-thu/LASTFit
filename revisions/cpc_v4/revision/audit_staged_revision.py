"""Audit pinned source, frozen case tracking and key staged blob hashes."""
from pathlib import Path
import json,hashlib,subprocess,datetime
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit'
def sha(b):return hashlib.sha256(b).hexdigest()
def git(*args):return subprocess.check_output(['git','-C',str(G),*args])
def main():
 manifest=json.loads((G/'verification/cpc_v4/SYNC_SHA256.json').read_text(encoding='utf8'));files=manifest['files']
 assert git('branch','--show-current').decode().strip()==manifest['branch']
 assert subprocess.run(['git','-C',str(G),'merge-base','--is-ancestor',manifest['baseline'],'HEAD']).returncode==0
 index={}
 for entry in git('ls-files','--stage','-z').split(b'\0'):
  if not entry:continue
  meta,name=entry.split(b'\t',1);mode,blob,stage=meta.split();assert stage==b'0';index[name.decode('utf8')]=blob.decode()
 missing=set(files)-set(index);assert not missing,sorted(missing)
 assert not [p for p in index if 'intel_runtime_environment' in p or (Path(p).name.startswith('external_job_pause') and p.endswith('.json'))]
 selected=[p for p in files if p.startswith(('src/','tests/','tools/'))]
 selected += [p for p in files if '/Optimized_20261126/' in p and '/jobs/' not in p and Path(p).name in ['Config.cfg','case.json','source.zip','files.sha256.json','SFSolver.exe','SFSolver_optimized.exe','steady_acceptance_probe.exe']]
 selected += ['revisions/cpc_v4/cpc_new_CPCstyle_CPC_v4.tex','revisions/cpc_v4/output/pdf/manuscript_v4_nose_domain_revision.pdf','revisions/cpc_v4/revision/current_delivery.json']
 cache={}
 for p in selected:
  blob=index[p]
  if blob not in cache:cache[blob]=sha(git('cat-file','blob',blob))
  assert cache[blob]==files[p]['sha256'],p
 report=dict(status='PASS',captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='All manifest files tracked; current production source, tests/tools, every case configuration/source ZIP/hash manifest and binary, plus paper snapshot verified against staged Git blobs. No new production convergence implied.',baseline=manifest['baseline'],branch=manifest['branch'],manifest_file_count=len(files),key_staged_files_checked=len(selected),unique_key_blobs_checked=len(cache),private_runtime_caches_and_external_pause_receipts_excluded=True,three_grid_convergence_claimed=False)
 p=R/'revision/staged_revision_checks.json';p.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
 dest=G/'verification/cpc_v4/STAGED_REVISION_CHECKS.json';dest.write_bytes(p.read_bytes())
 print(json.dumps(report,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
