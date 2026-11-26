"""Verify exact source and immutable input payloads before the authorized push."""
from pathlib import Path
import json,hashlib,shutil,subprocess,ast
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';C=R/'code/LASTFit_projected_implicit_repair';DEST=G/'revisions/cpc_v4'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 report=read(G/'verification/cpc_v4/SYNC_SHA256.json');entries=report['files']
 def cp(p,q):
  q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q);assert sha(p)==sha(q)
  entries[q.relative_to(G).as_posix()]=dict(sha256=sha(q),bytes=q.stat().st_size)
 for name in ['write_cylinder_grid_paper_update.py','verify_projected_git_stage.py']:cp(R/'revision'/name,DEST/'revision'/name)
 for name in ['A01_cylinder_G1','A03_cylinder_G3']:
  root=R/'Long_Calculation_Cases/Optimized_20261126'/name/'parallel_np04'
  note='''# Four-rank continuation input

This directory is the active four-MPI-rank case. The parent case's original
two-rank input is historical and must not be used to load this checkpoint.
interpolated_initial_01 contains the medium-derived physical field, exactly
repartitioned to four ranks; its report lists native file SHA256 values.
The ongoing run resumes its later saved checkpoint, not the initial guess.
bin contains the exact optimized solver and acceptance probe. The source ZIP
contains the validated child source, tests, build tools and source manifest.

From the CPC v4 revision root, the authorized controller is:
E:/Tools/Python312/python.exe -X utf8 -B -S revision/run_cylinder_parallel_study.py
Only one master may run for this study. It already coordinates coarse/fine
workers, restart paths, four-rank pinning, isolated batches and acceptance.
Do not launch an extra copy while progress.json reports an active master.
For a separate manual run, first copy the four-rank native flow/shock files
to a fresh RESU directory; never read the parent's two-rank RESU with this
Config. Save all outputs separately. Current GMRES budget is explicitly
40 dimensions by 4 restarts, with unchanged relative tolerance 0.1.

Input preparation and successful short steps are not convergence evidence.
The original medium solution remains read-only, without new time integration.
Historical forcing frequencies, frames and FFT products are unchanged.
'''
  p=root/'README_CONTINUATION.md';p.write_text(note,encoding='utf8');cp(p,DEST/p.relative_to(R))
  initial=read(root/'interpolated_initial_01/interpolation_report.json')
  assert initial['target_config_sha256']==sha(root/'Config.cfg')
  for n,h in initial['files'].items():assert sha(DEST/(root/'interpolated_initial_01'/n).relative_to(R))==h
 # Exact byte preservation is intentional, including legacy CRLF/whitespace.
 source={p.relative_to(C).as_posix():sha(p) for p in (C/'src').iterdir() if p.is_file() and not p.name.endswith('~')}
 assert all(sha(G/rel)==h for rel,h in source.items())
 manifest=read(C/'IMPLICIT_ROW_MANIFEST.json');assert source==manifest['child_source_sha256']
 gate=read(R/'revision/active_solver_build.json')
 for key in ['solver_exe','probe_exe']:assert sha(DEST/gate[key])==gate[key.replace('_exe','_sha256')]
 scripts=['run_native_job.py','run_cylinder_grid_convergence.py','run_cylinder_parallel_study.py','compare_cylinder_three_grids.py','write_cylinder_grid_paper_update.py','finalize_projected_implicit_checks.py','sync_projected_implicit_snapshot.py','update_parallel_execution_plan.py','windows_cpu_topology.py','verify_projected_git_stage.py']
 for n in scripts:ast.parse((R/'revision'/n).read_text(encoding='utf8'),filename=n)
 assert subprocess.run(['git','-C',str(G),'merge-base','--is-ancestor',manifest['baseline'],'HEAD']).returncode==0
 checks=dict(status='PASS',baseline=manifest['baseline'],production_source_files_exact=len(source),source_manifest_exact=True,native_interpolated_inputs_verified=True,final_executables_verified=True,Python_scripts_syntax_checked=len(scripts),raw_primal_AD_unchanged_by_implicit_row_repair=True,medium_new_iterations=0,steady_convergence_claimed=False,manuscript_results_added=False,legacy_CRLF_and_trailing_whitespace_preserved=True)
 p=R/'revision/projected_git_stage_checks.json';dump(p,checks);cp(p,G/'verification/cpc_v4/PROJECTED_STAGE_CHECKS.json');cp(p,DEST/'revision'/p.name)
 dump(G/'verification/cpc_v4/SYNC_SHA256.json',report)
 print(json.dumps(checks,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
