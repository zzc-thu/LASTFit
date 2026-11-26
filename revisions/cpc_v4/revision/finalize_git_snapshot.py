"""Refresh final planning/delivery notes and audit the exact staged research snapshot."""
from pathlib import Path
import json,hashlib,shutil,subprocess
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';D=G/'revisions/cpc_v4'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def cp(p,q):q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q);assert sha(p)==sha(q)
def main():
 for p in (R/'revision').iterdir():
  if p.is_file() and not p.name.endswith('~'):cp(p,D/p.relative_to(R))
 for p in (R/'output/Revision_20261126_Nose_Domain').iterdir():
  if p.is_file():cp(p,D/p.relative_to(R))
 for rel in ['AGENTS.md','README.md'] :cp(R/rel,D/rel)
 p=G/'CPC_V4_REVISION.md';s=p.read_text(encoding='utf8');s+='''
## Latest proposed consolidation after the paper snapshot

See `revisions/cpc_v4/revision/LNS_HIFiRE可行性与当前待补计算_20261126.md`.
The proposed new minimum is seven HIFiRE cases: three steady meshes, three
small-amplitude nonlinear responses on one common mesh, and one LNS response.
The previous eleven A/B/C case folders are preserved preparation history and
are not the new mandatory execution list. No seven-case runnable/accepted
bundle is claimed; geometry/restart/grid/resource compatibility must be settled.
The old parabola two-station/3.90% issue and historical E2/E3/E4 harmonic
evidence still need explicit handling. These planning changes add no completed
review item and no fabricated HIFiRE result to the paper snapshot.
''';p.write_text(s,encoding='utf8')
 files={p.relative_to(G).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for top in ['src','tests','tools','verification','revisions'] for p in (G/top).rglob('*') if p.is_file() and p.name!='SYNC_SHA256.json'}
 for p,v in files.items():assert v['bytes']<100_000_000,p
 parent=json.loads((R/'code/LASTFit_portability_repair/portability_parent.json').read_text(encoding='utf8'))
 for p in (R/'code/LASTFit_portability_repair/src').rglob('*'):
  if p.is_file() and not p.name.endswith('~') and p.suffix not in ['.obj','.mod','.o']:assert sha(p)==sha(G/p.relative_to(R/'code/LASTFit_portability_repair'))
 a=R/'Long_Calculation_Cases/Required_20261126';count=0
 for p in a.rglob('*'):
  if p.is_file():assert sha(p)==sha(D/p.relative_to(R));count+=1
 assert count==411,count
 record=dict(baseline=parent['baseline'],branch='revision/cpc-v4-nose-20261126',files=files,case_files_preserved=count,recommended_core_cases=7,new_HIFiRE_case_bundle_ready=False,production_runs_launched=False,frequency_modified=False)
 (G/'verification/cpc_v4/SYNC_SHA256.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
 print(json.dumps(dict(files=len(files),case_files=count,logical_MB=round(sum(v['bytes'] for v in files.values())/1e6,1),sha_scope='exact bytes; no CFD execution'),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
