"""Materialize the authorized revision branch without running any CFD jobs.

Copies the pinned accepted source, current revision materials and complete current
11-case folders. Excludes historical builds and intermediate executables outside
the explicitly prepared case bundles. SHA checks do not imply production acceptance.
"""
from pathlib import Path
import hashlib,json,shutil,subprocess,sys
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';P=R/'code/LASTFit_portability_repair';BASE='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def git(*args):return subprocess.check_output(['git','-C',str(G),*args],text=True,encoding='utf8').strip()
def copy(src,dest):
 dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dest);assert sha(src)==sha(dest)
def valid(p):return p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts and p.suffix.lower() not in ['.obj','.o','.mod','.pdb','.ilk','.exe','.dll']
def prepare():
 assert git('branch','--show-current')=='revision/cpc-v4-nose-20261126';assert git('rev-parse','HEAD')==BASE
 parent=read(P/'portability_parent.json');assert parent['baseline']==BASE
 checked=0
 for path,h in parent['parent_src_sha256'].items():
  if path in parent['changes'] or path.endswith('~'):continue
  assert sha(P/path)==h,path;checked+=1
 # The two portability-only changes are already recorded and remain explicit.
 for name in ['src','tests','tools']:
  for p in (P/name).rglob('*'):
   if valid(p):copy(p,G/p.relative_to(P))
 copy(P/'portability_parent.json',G/'verification/cpc_v4/portability_parent.json')
 copy(R/'code/LASTFit_implicit_repair/repair_manifest.json',G/'verification/cpc_v4/implicit_repair_manifest.json')
 for rel in ['results/operator_taylor/acceptance_time_spot_01/suite_metadata.json','results/temporal_native/acceptance_time_01/run_manifest.json']:
  m=read(R/rel);items=m.get('source_sha256',m.get('source_hashes'))
  for path,h in items.items():
   path=path.replace('\\','/')
   if path in parent['changes']:continue
   assert sha(P/path)==h,(rel,path)
 # Preserve exact accepted-source and case bytes instead of automatic EOL changes.
 attr=G/'.gitattributes';s=attr.read_text(encoding='utf8')
 s+='\n# Pinned CPC v4 source/case/provenance hashes require exact stored bytes.\nsrc/** -text\ntests/** -text\ntools/** -text\nverification/** -text\nrevisions/** -text\n'
 attr.write_text(s,encoding='utf8',newline='\n')
 dest=G/'revisions/cpc_v4'
 for root in ['Figure','figures_new','results','inputs','revision']:
  for p in (R/root).rglob('*'):
   if not valid(p):continue
   rel=p.relative_to(R)
   if root=='revision' and 'history' in p.relative_to(R/'revision').parts:continue
   # Full publisher papers are research inputs; store extraction products and
   # provenance, not duplicate publisher PDFs in the public repository.
   if root=='inputs' and p.suffix.lower()=='.pdf':continue
   copy(p,dest/rel)
 for rel in ['cpc_new_CPCstyle_CPC_v4.tex','AGENTS.md','README.md','review/cpc_new_CPCstyle_CPC_v3_baseline.tex']:
  copy(R/rel,dest/rel)
 # Case manifests contain hashes of the prepared binaries, so preserve every
 # case file, including the shared-byte Windows check executables and warm starts.
 for p in (R/'Long_Calculation_Cases/Required_20261126').rglob('*'):
  if p.is_file():copy(p,dest/p.relative_to(R))
 for p in (R/'output/Revision_20261126_Nose_Domain').rglob('*'):
  if p.is_file():copy(p,dest/p.relative_to(R))
 for rel in ['output/pdf/manuscript_v4_nose_domain_revision.pdf','output/pdf/审稿意见逐条回复_中文修订稿.pdf','output/pdf/已完成审稿意见逐条回复_中文.pdf','output/pdf/审稿意见完成进度_红字版.pdf']:
  copy(R/rel,dest/rel)
 examples=G/'example/blunt_cone_nose_archive';examples.mkdir(parents=True,exist_ok=True)
 (examples/'README.md').write_text('''# Recovered 30×101×40 nose archive (Figure 9)

Data, four original VTS pieces and their PVTS index are preserved under
`../../revisions/cpc_v4/results/five_degree_deep_search/recovered_nose5_30x101x40/`.
The native wall range is 0.02514457 ≤ s/r_n ≤ 1.48352985. This is only the spherical nose;
no downstream conical segment or unobserved pressure samples have been added.
The 61 interpolated metric stations span 0.05–1.45; they are not 61 independent wall nodes.
Original production Config, source revision and complete convergence history remain unverified.
This archived field was not recomputed with the repaired solver in this branch.
Do not substitute it for the separate baseline `blunt_cone_aoa1` restart.
''',encoding='utf8')
 (G/'CPC_V4_REVISION.md').write_text('''# CPC v4 revision, 2026-11-26

Branch `revision/cpc-v4-nose-20261126` starts exactly from
`dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`.
`src/` contains the accepted outlet/polar shared primal and AD tangent, GCL,
implicit and time-entry fixes. Portability changes relative to the accepted
implicit parent are restricted to Makefile and Read_Para; see
`verification/cpc_v4/portability_parent.json` and source SHA inventory.
Prior Windows Taylor, geometric/free-stream and finite-time test outputs are
in `revisions/cpc_v4/results/`; they are bounded regressions, not full production
validation. Linux native execution and performance have not been accepted.
No solver or production case was started by this synchronization.

Current paper/Chinese responses and the independently compiled LaTeX source ZIP:
`revisions/cpc_v4/output/Revision_20261126_Nose_Domain/`.
Use `revisions/cpc_v4/revision/current_delivery.json` for current artifacts;
older named previews/reports in the audit trail are historical.
Figure 8 retains original mesh/contour, Figure 9 uses only the recovered
30×101×40 nose extent. Revisions are marked red at word/phrase level.
Progress: 18 completed, 11 partial, 2 chiefly awaiting computations, out of 31.

All eleven prepared cases, including exact configuration, source ZIP,
Windows check binaries, warm-start inputs, build/run/acceptance scripts and
hash manifests, are in
`revisions/cpc_v4/Long_Calculation_Cases/Required_20261126/`.
They are NOT STARTED. Existing hard holds remain in place. Warm starts are
initial guesses, not accepted repaired-operator baseflows. Source/build scripts
retain the original recorded Windows paths where applicable; the case-local
scripts are the prepared standalone entry points. No bulk auto-run is supplied.
Historical frequencies, sampling frames and FFT products remain unchanged.
Intermediate build products and redundant old delivery PDFs are omitted;
current case bundles themselves are preserved byte-for-byte.
''',encoding='utf8')
 rootread=G/'README.md';old=rootread.read_text(encoding='utf8');rootread.write_text('# CPC v4 revision branch\n\nSee [revision entry and validation scope](CPC_V4_REVISION.md). The original README follows.\n\n'+old,encoding='utf8')
 files={p.relative_to(G).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for top in ['src','tests','tools','verification','revisions'] for p in (G/top).rglob('*') if p.is_file()}
 huge=[(p,v['bytes']) for p,v in files.items() if v['bytes']>=100_000_000];assert not huge,huge
 report=dict(baseline=BASE,branch=git('branch','--show-current'),parent_sources_checked=checked,files=files,case_files_preserved=411,production_runs_launched=False,frequency_modified=False)
 (G/'verification/cpc_v4/SYNC_SHA256.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
 (R/'revision/git_sync_prepared.json').write_text(json.dumps({k:v for k,v in report.items() if k!='files'}|dict(tracked_copy_files=len(files),logical_bytes=sum(v['bytes'] for v in files.values())),ensure_ascii=False,indent=2),encoding='utf8')
 print(json.dumps(dict(files=len(files),MB=round(sum(v['bytes'] for v in files.values())/1e6,1),parent_sources_checked=checked),ensure_ascii=False))
if __name__=='__main__':prepare()
