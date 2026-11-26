from pathlib import Path
import json,csv,math,struct,array
suite=Path(__file__).resolve().parents[1]/'runs/first_order_controls'
m=json.loads((suite/'run_manifest.json').read_text(encoding='utf-8-sig'));assert m['completed'] and len(m['cases'])==4
records=[]
for case in m['cases']:
 p=suite/case['name'];assert json.loads((p/'completed.json').read_text(encoding='utf-8'))['native_completed']
 rows=list(csv.reader((p/'metrics.csv').open(encoding='utf-8')));assert len(rows)==39
 r={x[0]:dict(rms=float(x[2]),max=float(x[3])) for x in rows if x[1]=='1'}
 assert all(math.isfinite(y) for x in r.values() for y in x.values())
 assert r['uniform_split_rhs']['max']<=1e-11 and r['time_GCL']['max']<=1e-11 and r['integrated_uniform_drift']['max']<=1e-12
 records.append(dict(case=case['name'],**r))
diff=[]
for model in [1,4]:
 for filename in ['initial_rhs.bin','final_drift.bin']:
  a=(suite/f'm{model}_move1_L1_np1'/filename).read_bytes();b=(suite/f'm{model}_move1_L1_np4'/filename).read_bytes()
  assert a[:12]==b[:12];x=array.array('d');y=array.array('d');x.frombytes(a[12:]);y.frombytes(b[12:])
  e=max(abs(v-w) for v,w in zip(x,y));assert e<=1e-11;diff.append(dict(model=model,field=filename,max_abs=e))
result=dict(status='PASS',cases=records,MPI_comparisons=diff)
(suite/'analysis.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(dict(status='PASS',cases=4,max_RHS=max(x['uniform_split_rhs']['max'] for x in records),max_drift=max(x['integrated_uniform_drift']['max'] for x in records))))
