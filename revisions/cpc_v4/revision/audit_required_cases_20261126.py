from pathlib import Path
import json,sys,hashlib,zipfile,math,csv
R=Path(__file__).resolve().parents[1];P=R/'Long_Calculation_Cases/Required_20261126'
sys.path.insert(0,str(R/'tools'));import case_tools as ct
m=json.loads((P/'cases_manifest.json').read_text(encoding='utf-8'));assert m['case_count']==11
configs={};rows=[];repo=R/'code/LASTFit_portability_repair'
for case in m['cases']:
    root=P/case['case_id'];meta,c=ct.verify(root);configs[meta['case_id']]=c
    assert meta['status']=='not_run' and not meta['production_result_exists']
    assert not list(root.rglob('run_record.json')) and not list(root.rglob('accepted_baseflow.json'))
    assert ct.sha(root/'bin/SFSolver.exe')==ct.sha(repo/'build_clean/SFSolver.exe')
    assert ct.sha(root/'bin/production_probe.exe')==ct.sha(repo/'build_clean/production_probe.exe')
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        for f in (repo/'src').iterdir():
            if f.is_file():assert z.read('src/'+f.name)==f.read_bytes(),f.name
        assert z.read('tests/production_probe.f90')==(R/'tools/production_probe.f90').read_bytes()
        assert 'use mpi' in z.read('src/Read_Para.f90').decode().lower()
    assert '-Raw -Encoding UTF8' in (root/'run_case.ps1').read_text(encoding='utf-8')
    if meta['baseflow_case']:
        par=P/meta['baseflow_case'];pc=ct.config(par/'Config.cfg')
        assert all(c[k]==pc[k] for k in ct.CONTRACT)
        assert not list((root/'RESU').glob('*')) and not list((root/'RESU_STEADY').glob('*'))
        assert ct.sha(par/'bin/SFSolver.exe')==ct.sha(root/'bin/SFSolver.exe')
    if meta.get('warm_start_staged_in_RESU'):
        warm=json.loads((root/'provenance/warm_start_NOT_accepted.json').read_text(encoding='utf-8'))
        assert len(warm['files'])==meta['ranks']*2
        for name,h in warm['files'].items():
            assert ct.sha(root/'RESU'/name)==h==ct.sha(Path(warm['source'])/name)
    try:ct.run_check(root)
    except (AssertionError,FileNotFoundError):pass
    else:raise AssertionError('Unreviewed case passed Run gate')
    rows.append(dict(case=meta['case_id'],static_integrity='PASS',launch='BLOCKED',baseflow=meta['baseflow_case'],ranks=meta['ranks']))
for prefix,ids in [('B',['B02_parabola_NS_eps5.00e-04','B03_parabola_NS_eps2.50e-04','B04_parabola_NS_eps1.25e-04','B05_parabola_LNS']),('C',['C02_cone3D_NS','C03_cone3D_LNS'])]:
    group=[configs[n] for n in ids]
    for key in ct.CONTRACT+['fixeddeltatime','lns_dt','stepswritedata','totaltimesteps','lns_steps_max','k_infty','pert_type']:
        assert len({x[key] for x in group})==1,(prefix,key)
    assert all(x['fixeddeltatime']==x['lns_dt'] for x in group)
for key in ['mach_ref','re_ref','te_ref','twall','gamma','pr_ref','r_head','geometry_type']:
    assert len({configs[f'A0{i}_cylinder_G{i}'][key] for i in [1,2,3]})==1
assert [configs[f'A0{i}_cylinder_G{i}']['nx']-1 for i in [1,2,3]]==[50,100,200]
assert [configs[f'A0{i}_cylinder_G{i}']['ny']-1 for i in [1,2,3]]==[30,60,120]
record=dict(status='PASS',case_count=11,source_and_binary_hashes_verified=True,baseflow_grid_physics_partition_contracts='PASS',
  paired_steps_and_export_times='PASS',warm_starts_are_not_accepted_baseflows=True,all_run_gates_blocked=True,
  no_MPI_or_solver_or_pilot_launched=True,frequency_and_historical_FFT_changed=False,details=rows)
(R/'revision/required_cases_checks_20261126.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in record.items() if k!='details'},ensure_ascii=False,indent=2))
