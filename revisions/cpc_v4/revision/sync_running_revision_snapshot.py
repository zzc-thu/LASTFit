"""Stage an immutable science/input snapshot; never copy a live native job.

The authorized Git worktree is independent of the active calculation directory.
Private environment caches and local process-pause receipts are excluded.
"""
from pathlib import Path
import json,hashlib,shutil,subprocess,datetime
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';P=R/'code/LASTFit_portability_repair';DEST=G/'revisions/cpc_v4';BASE='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def cp(p,q):
 q.parent.mkdir(parents=True,exist_ok=True)
 if not q.exists() or sha(p)!=sha(q):shutil.copy2(p,q)
 assert sha(p)==sha(q)
def valid(p):return p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts and p.suffix.lower() not in ['.obj','.mod','.o','.pdb','.ilk']
def main():
 assert subprocess.check_output(['git','-C',str(G),'branch','--show-current'],text=True).strip()=='revision/cpc-v4-nose-20261126'
 parent=read(P/'portability_parent.json');assert parent['baseline']==BASE
 for rel,h in parent['parent_src_sha256'].items():
  if rel not in parent['changes'] and not rel.endswith('~'):assert sha(P/rel)==h,rel
 for top in ['src','tests','tools','docs']:
  if not (P/top).exists():continue
  for p in (P/top).rglob('*'):
   if valid(p) and p.suffix.lower() not in ['.exe','.dll']:cp(p,G/p.relative_to(P))
 cp(P/'portability_parent.json',G/'verification/cpc_v4/portability_parent.json')
 for p in (R/'revision').iterdir():
  if not valid(p) or p.name.startswith('external_job_pause') or p.name=='git_sync_completed.json':continue
  cp(p,DEST/p.relative_to(R))
 # Discard only private local-process receipts from the unpublished draft
 # copy. The original records and all research checkpoints remain untouched.
 for p in (DEST/'revision').glob('external_job_pause*.json'):
  assert p.parent==DEST/'revision';p.unlink()
 for rel in ['AGENTS.md','README.md']:cp(R/rel,DEST/rel)
 O=R/'Long_Calculation_Cases/Optimized_20261126';finished=[];active=[]
 for root in O.iterdir():
  if root.name=='shared' or root.is_file():
   for p in ([root] if root.is_file() else root.rglob('*')):
    if valid(p):cp(p,DEST/p.relative_to(R))
   continue
  if not (root/'case.json').exists():continue
  for p in root.rglob('*'):
   if valid(p) and 'jobs' not in p.relative_to(root).parts:cp(p,DEST/p.relative_to(R))
  for job in (root/'jobs').glob('*'):
   record=job/'run_record.json'
   if not record.exists():active.append(str(job.relative_to(R)));continue
   info=read(record)
   if info['status'] in ['starting','running']:active.append(str(job.relative_to(R)));continue
   # Finished/failed jobs are immutable audit evidence; a failed exit never
   # becomes an accepted baseflow merely because its files are synchronized.
   finished.append(dict(job=job.relative_to(R).as_posix(),status=info['status'],exit_code=info.get('exit_code')))
   for p in job.rglob('*'):
    if valid(p):cp(p,DEST/p.relative_to(R))
 snapshot=dict(captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Immutable input and ended-job snapshot, not a live monitoring endpoint or convergence certificate.',completed_job_snapshots=finished,live_or_incomplete_jobs_not_copied=active,current_runtime_progress='results/cylinder_grid_convergence_20261126/progress.json',three_grid_result_accepted=False,frequencies_frames_fft_modified=False)
 (DEST/'LIVE_COMPUTE_SNAPSHOT.json').write_text(json.dumps(snapshot,ensure_ascii=False,indent=2),encoding='utf8')
 for name in ['hifire_baseflow_reaudit_20261126']:
  for p in (R/'results'/name).rglob('*'):
   if valid(p) and p.suffix.lower() not in ['.exe','.dll']:cp(p,DEST/p.relative_to(R))
 (G/'CPC_V4_REVISION.md').write_text('''# CPC v4 revision and current calculation

This branch starts exactly from dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13.
`src` includes the verified shared outlet/polar primal and AD, GCL, implicit
and time-entry repairs. Added portability changes and final steady-state
checkpoint I/O are enumerated in verification/cpc_v4/portability_parent.json.
The final-save I/O change preserves identical Q/XYZ/H/V in a native ten-step
old/new comparison. It does not change nonlinear/AD mathematics or NS/LNS
time-series exports. Linux native execution remains unverified.

Paper and Chinese responses: revisions/cpc_v4/output/Revision_20261126_Nose_Domain.
Figure 8 retains the original mesh/contour; Figure 9 uses only the recovered
30×101×40 nose domain. Red changes are at word/phrase level. Current evidence
supports 18 complete / 11 partial / 2 chiefly computational reviewer items.
No unconverged three-grid values were added to the manuscript.

The latest authorized priority is the cylinder 51×31×20, 101×61×20 and
201×121×20 spatial study. All initial guesses were interpolated/repartitioned
from the archived converged medium field; each must re-converge under the
repaired operator. Independent equation RHS, raw checkpoint boundary
projection, shock velocity/acceleration and additional-iteration changes
are separately checked. Warm interpolation and short pilots are not acceptance.

Current 16-directory input/preparation bundle (not 16 mandatory long runs):
revisions/cpc_v4/Long_Calculation_Cases/Optimized_20261126.
It includes cylinder grids, optional three HIFiRE grids, common-baseflow
NS/LNS designs and later cold performance/scaling inputs. Earlier Required_20261126
directories are retained preparation history. See current_execution_plan.json
and 圆柱三网格执行说明.md in revisions/cpc_v4/revision for the current order.

LIVE_COMPUTE_SNAPSHOT.json lists exactly which ended jobs were copied and
which live/incomplete jobs were excluded. This Git commit is a frozen
snapshot; local continuing checkpoint files are deliberately not copied while
being written. Native exit zero alone is not a steady convergence certificate.
All old frequencies, sampling frames and FFT products remain unchanged.
Private runtime environment and process-pause identity receipts are not included.
''',encoding='utf8')
 files={p.relative_to(G).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for top in ['src','tests','tools','docs','verification','revisions'] if (G/top).exists() for p in (G/top).rglob('*') if valid(p) and p.name!='SYNC_SHA256.json'}
 huge=[(p,v['bytes']) for p,v in files.items() if v['bytes']>=100_000_000];assert not huge,huge
 report=dict(baseline=BASE,branch='revision/cpc-v4-nose-20261126',files=files,production_runs_launched=True,three_grid_convergence_established=False,ended_jobs=len(finished),live_jobs_excluded=active,frequency_modified=False)
 (G/'verification/cpc_v4/SYNC_SHA256.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
 print(json.dumps(dict(files=len(files),logical_MB=round(sum(v['bytes'] for v in files.values())/1e6,1),ended_jobs=len(finished),live_jobs_excluded=len(active)),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
