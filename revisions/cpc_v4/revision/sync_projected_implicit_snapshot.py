"""Incremental, immutable snapshot of the validated implicit repair and cases.

Does not publish running checkpoints or copy private runtime/process receipts.
The root Git solver is the active child, never the preserved legacy parent.
"""
from pathlib import Path
import json,hashlib,shutil,subprocess,datetime,zipfile
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';C=R/'code/LASTFit_projected_implicit_repair';DEST=G/'revisions/cpc_v4';O=R/'Long_Calculation_Cases/Optimized_20261126'
BASE='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=read(G/'verification/cpc_v4/SYNC_SHA256.json');entries=manifest['files'];touched=[]
def cp(p,q):
 h=sha(p);rel=q.relative_to(G).as_posix()
 if not q.exists() or q.stat().st_size!=p.stat().st_size or entries.get(rel,{}).get('sha256')!=h:
  q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q);assert sha(q)==h
 entries[rel]=dict(sha256=h,bytes=p.stat().st_size);touched.append(rel)
def valid(p):return p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts and p.suffix.lower() not in ['.obj','.mod','.o','.pdb','.ilk']
def publish_tree(folder,target,executables=False):
 for p in folder.rglob('*'):
  if valid(p) and (executables or p.suffix.lower() not in ['.exe','.dll']):cp(p,target/p.relative_to(folder))
def main():
 assert subprocess.check_output(['git','-C',str(G),'branch','--show-current'],text=True).strip()=='revision/cpc-v4-nose-20261126'
 gate=read(R/'revision/active_solver_build.json');assert gate['status']=='PASS' and read(C/'IMPLICIT_ROW_MANIFEST.json')['baseline']==BASE
 for top in ['src','tests','tools','docs']:
  if (C/top).exists():
   publish_tree(C/top,G/top);publish_tree(C/top,DEST/'code/LASTFit_projected_implicit_repair'/top)
 for name in ['IMPLICIT_ROW_MANIFEST.json','projected_implicit_full.patch','portability_parent.json','REPAIR_STATUS.md']:
  if (C/name).exists():
   cp(C/name,DEST/'code/LASTFit_projected_implicit_repair'/name)
   if name in ['IMPLICIT_ROW_MANIFEST.json','projected_implicit_full.patch']:cp(C/name,G/'verification/cpc_v4'/name)
 for key in ['solver_exe','probe_exe']:
  p=R/gate[key];assert sha(p)==gate[key.replace('_exe','_sha256')];cp(p,DEST/p.relative_to(R))
 for p in (R/'revision').iterdir():
  if valid(p) and not p.name.startswith('external_job_pause') and p.name!='git_sync_completed.json':cp(p,DEST/'revision'/p.name)
 for name in ['AGENTS.md','README.md']:cp(R/name,DEST/name)
 evidence=['implicit_native/acceptance_independent_rows_final_20261127','mpi_output_buffer_20261127']
 for name in evidence:publish_tree(R/'results'/name,DEST/'results'/name)
 # Each new runtime case is independently supplied with source and executables.
 archive=R/'revision/LASTFit_projected_implicit_source_20261127.zip'
 with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
  for top in ['src','tests','tools','docs']:
   for p in (C/top).rglob('*'):
    if valid(p) and p.suffix.lower() not in ['.exe','.dll']:z.write(p,p.relative_to(C).as_posix())
  for name in ['IMPLICIT_ROW_MANIFEST.json','projected_implicit_full.patch']:z.write(C/name,name)
 cp(archive,DEST/'revision'/archive.name)
 finished=[];active=[]
 for name in ['A01_cylinder_G1','A03_cylinder_G3']:
  outer=O/name;root=outer/'parallel_np04';cp(outer/'active_run_case.json',DEST/(outer/'active_run_case.json').relative_to(R))
  (root/'bin').mkdir(exist_ok=True)
  for key in ['solver_exe','probe_exe']:shutil.copy2(R/gate[key],root/'bin'/Path(gate[key]).name)
  shutil.copy2(archive,root/archive.name)
  for p in root.rglob('*'):
   if valid(p) and 'jobs' not in p.relative_to(root).parts:cp(p,DEST/p.relative_to(R))
  for job in list((outer/'jobs').glob('*'))+list((root/'jobs').glob('*')):
   record=job/'run_record.json'
   if not record.exists():continue
   info=read(record)
   if info['status'] in ['starting','running']:active.append(job.relative_to(R).as_posix());continue
   rel=(DEST/record.relative_to(R)).relative_to(G).as_posix()
   if entries.get(rel,{}).get('sha256')==sha(record):continue
   publish_tree(job,DEST/job.relative_to(R),executables=True)
   finished.append(dict(job=job.relative_to(R).as_posix(),status=info['status'],exit_code=info.get('exit_code')))
 snapshot=dict(captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Immutable ended-job and input snapshot, not a live endpoint or steady convergence certificate.',active_solver=gate,ended_jobs_copied_this_sync=finished,live_jobs_excluded=active,medium_new_iterations=0,coarse_fine_acceptance=False,frequency_modified=False)
 snapshot_path=R/'revision/projected_implicit_git_snapshot.json';dump(snapshot_path,snapshot);cp(snapshot_path,DEST/'LIVE_COMPUTE_SNAPSHOT.json');cp(snapshot_path,DEST/'revision'/snapshot_path.name)
 description='''# CPC v4 active source and computation

Baseline: dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13.
Root src/tests/tools now contain the validated projected implicit-system repair.
The legacy parent is retained locally, not the active source. The shared raw
nonlinear/AD kernels and generic GMRES algorithm are unchanged by this repair.
Boundary rows in implicit RHS/action are selected consistently. The default
Krylov budget remains 10-by-2; coarse/fine inputs explicitly select 40-by-4,
with unchanged relative tolerance 0.1. See verification/cpc_v4 for evidence.
The 13-configuration, 234-threshold, 12-MPI-comparison final suite passed.
These bounded software tests do not certify steady production convergence.

Coarse 51x31x20 and fine 201x121x20 are resumed concurrently, four MPI ranks
each on disjoint physical cores. Their parallel_np04 folders include inputs,
native interpolated initial files, source ZIP and the exact two executables.
The original published 101x61x20 medium solution is retained, not marched.
Its native field exactly matches the paper temperature/heat-flux source;
the older wall-pressure curve is separately archived. A newly verified
same-operator medium fixed point or formal three-grid GCI is not claimed.

Current plan: revisions/cpc_v4/revision/current_execution_plan.json.
Master: revisions/cpc_v4/revision/run_cylinder_parallel_study.py.
Runtime progress is local; LIVE_COMPUTE_SNAPSHOT.json describes frozen ended
jobs only. Never run a second master on the same progress directory.
Only after real coarse/fine acceptance may comparison and word-level red
manuscript/Chinese response drafts be generated. PDF visual review remains
required. The existing paper snapshot and reviewer completion count are not
advanced by preparation or pilot calculations. Linux execution is unverified.
Historical frequencies, sampling frames and FFT data remain unchanged.
'''
 (G/'CPC_V4_REVISION.md').write_text(description,encoding='utf8')
 entries['CPC_V4_REVISION.md']=dict(sha256=sha(G/'CPC_V4_REVISION.md'),bytes=(G/'CPC_V4_REVISION.md').stat().st_size)
 assert not [(k,v['bytes']) for k,v in entries.items() if v['bytes']>=100_000_000]
 manifest.update(files=entries,active_solver=gate,concurrent_coarse_fine=True,medium_new_iterations=0,three_grid_convergence_established=False,frequency_modified=False,incremental_snapshot=snapshot)
 dump(G/'verification/cpc_v4/SYNC_SHA256.json',manifest)
 print(json.dumps(dict(files_touched=len(touched),ended_jobs_new=len(finished),live_jobs_excluded=len(active),total_manifest_files=len(entries)),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
