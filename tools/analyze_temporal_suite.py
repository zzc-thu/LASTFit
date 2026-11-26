from pathlib import Path
import sys,json,csv,hashlib
P=Path(__file__).resolve().parents[1];R=P.parents[1]
O=R/'results/temporal_native'/sys.argv[1]
m=json.loads((O/'run_manifest.json').read_text(encoding='utf-8-sig'))
assert m['completed'] and all(c['exit_code']==0 for c in m['records'])
for name,sha in m['source_hashes'].items():
    assert hashlib.sha256((P/name).read_bytes()).hexdigest()==sha,name
cases=[]
for c in m['cases']:
    rows=list(csv.DictReader((O/c['name']/'temporal_contracts.csv').open()))
    values={}
    for row in rows:values.setdefault(row['check'],[]).append(float(row['value']))
    assert len(values['forcing_mode_error'])==12 and max(values['forcing_mode_error'])<5e-15
    assert len(values['oscillator_order'])==3 and all(3.6<v<4.5 for v in values['oscillator_order'])
    assert values['zero_startup_error']==[0] and values['checkpoint_guard_controls_pass']==[1]
    assert max(values['XYZ_update_error'])<1e-14
    cases.append(dict(case=c['name'],values=values))
comparisons=[]
for model in [1,4]:
    a=next(c['values'] for c in cases if c['case']==f'model{model}_low_np1')
    b=next(c['values'] for c in cases if c['case']==f'model{model}_low_np4')
    for key in ['forced_startup_q_sum','forced_startup_h_sum','forced_startup_v_sum']:
        rel=abs(a[key][0]-b[key][0])/max(abs(a[key][0]),abs(b[key][0]),1e-30)
        assert rel<1e-9,(model,key,rel)
        comparisons.append(dict(model=model,quantity=key,relative=rel))
result=dict(status='PASS',configurations=len(cases),cases=cases,MPI_comparisons=comparisons,
    source_snapshot='run_manifest.json',frequency_inputs_changed=False,
    scope='Analytic forcing and oscillator temporal order; real coupled tangent startup smoke only. Not physical flow temporal convergence.')
(O/'analysis.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='PASS',configurations=len(cases),orders=cases[0]['values']['oscillator_order'],maximum_MPI=max(c['relative'] for c in comparisons)),indent=2))
