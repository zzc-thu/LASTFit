from pathlib import Path
import json,hashlib,shutil,zipfile,importlib.util,math,re,subprocess
R=Path(__file__).resolve().parents[1];P=R/'Long_Calculation_Cases'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def cp(src,dst):
    if dst.exists():assert sha(src)==sha(dst)
    else:shutil.copy2(src,dst)
m=json.loads((P/'cases_manifest.json').read_text(encoding='utf-8'))
assert m['case_count']==33 and len(m['cases'])==33 and not m['production_runs_launched']
# Add independent provenance not required for executable linking.
control=P/'L08_cone_L2_legacy_target'
for name in ['CONTROL_MANIFEST.json','outlet_target_only.patch']:
    cp(R/'code/LASTFit_outlet_control'/name,control/'provenance'/name)
for c in m['cases']:
    p=P/c['case_id']
    if 'cylinder' in c['case_id']:
        cp(Path(r'F:/article/博士/cpc/cpc_new_CX/cpc_new/source_zhong1998.pdf'),p/'reference/Zhong1998_source.pdf')
        cp(R/'review/citation_sources/tewfik1960_crossref.json',p/'reference/Tewfik1960_metadata.json')
    write(p/'files.sha256.json',{f.relative_to(p).as_posix():sha(f) for f in sorted(p.rglob('*')) if f.is_file() and f.name!='files.sha256.json'})
spec=importlib.util.spec_from_file_location('casecheck',R/'tools/case_tools.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
allcfg={};details=[];total_bytes=0
for c in m['cases']:
    p=P/c['case_id'];meta,cfg=mod.verify(p);allcfg[c['case_id']]=cfg
    assert c['status']=='not_run' and not c['production_result_exists']
    assert all(int(cfg[x])==cfg[x] and 0<=cfg[x]<=2147483647 for x in ['nx','ny','nz','totaltimesteps','lns_steps_max','stepswritedata'])
    assert min(cfg[x] for x in ['gamma','mach_ref','re_ref','te_ref','pr_ref'])>0
    assert c['ranks']==int(cfg['npx0']*cfg['npz0'])
    expected=R/'code'/('LASTFit_outlet_control/build_control' if c['legacy_pressure_target_control'] else 'LASTFit_implicit_repair/build_clean')
    assert all(sha(p/'bin'/name)==sha(expected/name) for name in ['SFSolver.exe','production_probe.exe'])
    with zipfile.ZipFile(p/'source.zip') as z:
        assert z.read('LICENSE')
        names=z.namelist();assert all('..' not in Path(n).parts and not Path(n).is_absolute() for n in names)
        repo=R/'code'/('LASTFit_outlet_control' if c['legacy_pressure_target_control'] else 'LASTFit_implicit_repair')
        for f in (repo/'src').glob('*.f90'):assert z.read('src/'+f.name)==f.read_bytes(),f.name
        nm=z.read('src/Read_Para.f90').decode('utf-8')
        section=nm[nm.index('namelist /InitialSettings/'):nm.index('! Read Parameters Using Namelist')]
        allowed=set(re.findall(r'\b[A-Za-z_]\w*\b',section.lower()))
        assert set(cfg)<=allowed,sorted(set(cfg)-allowed)
    for sub in ['RESU','RESU_STEADY']:assert not list((p/sub).glob('*')),'Old checkpoint must not be preinstalled'
    # Gates are intentionally unresolved: no production launcher is called.
    rejected=False
    try:mod.run_check(p)
    except (AssertionError,FileNotFoundError):rejected=True
    assert rejected,'A not-yet-validated case unexpectedly passed its launch gate'
    if c['baseflow_case']:
        par=P/c['baseflow_case'];pc=mod.config(par/'Config.cfg')
        assert all(cfg[k]==pc[k] for k in mod.CONTRACT)
    size=sum(f.stat().st_size for f in p.rglob('*') if f.is_file());total_bytes+=size
    details.append(dict(case=c['case_id'],static_integrity='PASS',not_run=True,launch_guard='blocked_as_expected',bytes=size))
for prefix in ['L05_parabola','L07_hifire']:
    groups=[]
    for method in ['NS','LNS']:
        group=[allcfg[f'{prefix}_{method}_{lev}'] for lev in ['dt','dt2','dt4']]
        durations=[x['totaltimesteps']*x['fixeddeltatime'] for x in group]
        spacings=[x['stepswritedata']*x['fixeddeltatime'] for x in group]
        assert max(durations)-min(durations)<1e-12 and max(spacings)-min(spacings)<1e-12
        assert all(x['fixeddeltatime']==x['lns_dt'] for x in group)
        groups.append(durations[0])
    assert groups[0]==groups[1]
assert allcfg['L08_cone_L2_legacy_target']==allcfg['L03_cone_L2_GMRES']
for e in ['E2','E3']:
    a=allcfg[f'L07_hifire_NS_{e}_optional'];b=allcfg['L07_hifire_NS_dt']
    assert {k for k in a if a[k]!=b[k]}=={'epsilon'}
assert {x for c in m['cases'] for x in c['task_ids']}=={f'L{i:02d}' for i in range(1,11)}
# Exercise the Linux build-copy recipe without claiming a Linux compiler run.
smoke=R/'tmp/linux_recipe_smoke'
if not smoke.exists():
    (smoke/'tools').mkdir(parents=True);shutil.copy2(P/m['cases'][0]['case_id']/'source.zip',smoke/'source.zip')
    shutil.copy2(R/'tools/prepare_linux_build.py',smoke/'tools/prepare_linux_build.py')
    subprocess.run([r'E:/Tools/Python312/python.exe','-B','-S',str(smoke/'tools/prepare_linux_build.py')],check=True)
compat=json.loads((smoke/'rebuild_source_linux/linux_build_preparation.json').read_text())
assert compat['status']=='prepared_not_linux_validated' and compat['numerical_primal_and_AD_unchanged']
reader=(smoke/'rebuild_source_linux/src/Read_Para.f90').read_text();assert 'use mpi, only: MPI_Bcast' in reader
mk=(smoke/'rebuild_source_linux/src/Makefile').read_text();assert next(l for l in mk.splitlines() if l.startswith('main.o:')).endswith('Module_LNS.o')
record=dict(status='PASS',case_directories=33,optional_cases=sum(c['optional'] for c in m['cases']),
 total_static_bytes=total_bytes,source_and_exe_hashes_verified=True,all_static_Configs_supported_by_native_namelist=True,
 all_L01_to_L10_covered=True,time_levels_have_equal_windows_and_export_times=True,
 no_old_checkpoints_staged=True,no_production_runs_launched=True,unvalidated_launches_blocked=True,
 Linux_recipe_preparation='PASS; native Linux compilation remains unverified',details=details)
write(R/'revision/long_case_pack_checks.json',record)
print(json.dumps({k:v for k,v in record.items() if k!='details'},ensure_ascii=False,indent=2))
