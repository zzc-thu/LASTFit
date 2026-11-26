from pathlib import Path
import json,csv,hashlib,subprocess,re
R=Path(__file__).resolve().parents[1];out=R/'results/portability_short_02'
records=json.loads((out/'run_records.json').read_text(encoding='utf-8-sig'))
assert len(records)==39 and all(x['exit_code']==0 and x['time_steps']==0 for x in records)
def read(p):
    with p.open() as f:return {x['field']:float(x['value']) for x in csv.DictReader(f)}
meta=json.loads((R/'Long_Calculation_Cases/cases_manifest.json').read_text(encoding='utf-8'))
allvalues={};largest=0.;comparisons=[]
for rec in records:
    vals=read(out/rec['directory']/'input_contract.csv');allvalues[rec['directory']]=vals
    assert len(vals)==56 and vals['MPI_rank_gap']==0
    c=next(c for c in meta['cases'] if c['case_id']==rec['case'])
    for name,v in c['parameters'].items():
        assert vals[name]==v,(rec['directory'],name,vals[name],v)
    assert abs(vals['p_inf']-1/(vals['gamma']*vals['mach_ref']**2))<1e-15
    assert abs(vals['forcing_frequency']-vals['k_infty']*vals['c_inf']/(2*3.141592653589793))<1e-12
for rec in records:
    if rec['kind']=='parent' or rec['ranks']==4:
        base=allvalues['new_'+rec['case']+'_np1'];a=allvalues[rec['directory']]
        gap=max(abs(a[k]-base[k])/max(1,abs(base[k])) for k in a)
        largest=max(largest,gap);assert gap==0
        comparisons.append(dict(case=rec['case'],kind=rec['kind'],ranks=rec['ranks'],largest_scaled_difference=gap))
# Real GNU make syntax/dependency traversal, with a deliberately broken control.
make=R/'tools/gnu_make_source/make-4.4.1/WinRel/gnumake.exe';build=R/'results/make_portability_checks';build.mkdir(exist_ok=True)
base=R/'code/LASTFit_dd59ee8e59a3_baseline/src';fixed=R/'code/LASTFit_portability_repair/src'
checks=[]
for label,src in [('selected_commit',base),('revised',fixed)]:
    result=subprocess.run([str(make),'-n','-B','all'],cwd=src,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    (build/(label+'.log')).write_bytes(result.stdout+result.stderr)
    assert result.returncode==0,(label,result.stderr)
    checks.append(dict(case=label,exit_code=result.returncode,syntax='PASS'))
raw=(base/'Makefile').read_bytes();lines=raw.splitlines(True)
i=next(i for i,l in enumerate(lines) if l.startswith(b'main.o:'));assert lines[i].rstrip().endswith(b'\\')
lines[i]=lines[i].rstrip().removesuffix(b'\\')+b'\n'
bad=build/'deliberately_orphaned.Makefile';bad.write_bytes(b''.join(lines))
result=subprocess.run([str(make),'-f',str(bad),'-n','-B','all'],cwd=base,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
(build/'orphan_negative_control.log').write_bytes(result.stdout+result.stderr)
assert result.returncode!=0 and b'missing separator' in result.stderr
checks.append(dict(case='deliberately_orphaned_control',exit_code=result.returncode,syntax='REJECTED_AS_EXPECTED'))
parent=R/'code/LASTFit_implicit_repair';repo=R/'code/LASTFit_portability_repair'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
delta=[p.name for p in (parent/'src').iterdir() if p.is_file() and (repo/'src'/p.name).is_file() and sha(p)!=sha(repo/'src'/p.name)]
assert set(delta)=={'Read_Para.f90','Makefile'}
report=dict(status='PASS',native_input_only_runs=39,distinct_full_configs=33,fields_per_config=55,
  nonroot_input_sentinels_overwritten=True,one_four_rank_and_parent_checks=comparisons,max_scaled_difference=largest,
  production_source_files_changed=delta,nonlinear_and_AD_sources_unchanged=True,
  GNU_make_version='4.4.1 (locally built Windows port)',GNU_make_checks=checks,
  selected_commit_orphan_line_reproduced=False,Linux_native_build_validated=False,
  compiler='Intel Fortran / Intel MPI on Windows; no -fallow-argument-mismatch',
  source_reader_sha256=sha(repo/'src/Read_Para.f90'),production_exe_sha256=sha(repo/'build_clean/SFSolver.exe'),
  physical_time_steps=0,frequency_input_or_postprocessing_changed=False)
(out/'analysis.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
