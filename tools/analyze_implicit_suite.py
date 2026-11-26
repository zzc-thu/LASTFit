from pathlib import Path
import array,csv,hashlib,json,math,struct,sys
repo=Path(__file__).resolve().parents[1];R=repo.parents[1]
suite=R/'results/implicit_native'/sys.argv[1]
m=json.loads((suite/'run_manifest.json').read_text(encoding='utf-8-sig'))
assert m['completed'] and len(m['records'])==len(m['cases'])
failures=[];cases=[]
for case in m['cases']:
    rows=list(csv.DictReader((suite/case['name']/'implicit_contracts.csv').open()))
    expected_names=['scaled_identity_error','zero_rhs_error','restarted_true_relative_residual',
      'budget_failure_status','singular_operator_failure_status','selector_contract',
      'production_action_AD_relative_error','matvec_state_cache_mutation','production_action_zero',
      'coupled_true_linear_residual','coupled_known_solution_error','GMRES_step_true_linear_residual',
      'GMRES_step_nonlinear_rhs_ratio','GMRES_step_geometry_cache_error','DPLUR_step_dt',
      'DPLUR_step_geometry_cache_error','DPLUR_step_nonlinear_rhs_ratio',
      'dense_nonnormal_solution_error','selected_rhs_reference_error',
      'implicit_primal_taylor_error_eps1','implicit_primal_taylor_error_eps2','implicit_primal_taylor_error_eps3',
      'implicit_primal_taylor_ratio_21','implicit_primal_taylor_ratio_32']
    assert [r['check'] for r in rows]==expected_names,case['name']
    values={r['check']:float(r['value']) for r in rows}
    for r in rows:
        v,t=float(r['value']),float(r['tolerance'])
        if not math.isfinite(v) or (t>=0 and abs(v)>t*(1+1e-12)):
            failures.append(dict(case=case['name'],check=r['check'],value=v,limit=t))
    cases.append(dict(case=case,values=values))
def load(p):
    raw=p.read_bytes();dims=struct.unpack_from('<3i',raw);a=array.array('d');a.frombytes(raw[12:]);return dims,a
mpi=[]
for model in [1,4]:
    for high in [0,1]:
        ref=f'model{model}_{"high" if high else "low"}_np1'
        for ranks in [2,4]:
            name=f'model{model}_{"high" if high else "low"}_np{ranks}'
            if not (suite/name).exists():continue
            for filename in ['action.bin','linear_solution.bin']:
                da,a=load(suite/ref/filename);db,b=load(suite/name/filename)
                assert da==db and len(a)==len(b)
                absolute=max(abs(x-y) for x,y in zip(a,b))
                scale=max(1.,max(abs(x) for x in a));relative=absolute/scale
                if relative>1e-10:failures.append(dict(case=name,check='MPI '+filename,value=relative,limit=1e-10))
                mpi.append(dict(reference=ref,case=name,file=filename,max_abs=absolute,relative=relative))
for path,sha in m['source_hashes'].items():
    assert hashlib.sha256((repo/path.replace('\\','/')).read_bytes()).hexdigest()==sha,path
result=dict(status='PASS' if not failures else 'FAIL',cases=cases,diagnostic_records=len(cases)*len(expected_names),
    numeric_threshold_checks=sum(float(r['tolerance'])>=0 for r in rows)*len(cases),MPI_comparisons=mpi,
    failures=failures,scope='Native algebra, exact shared-AD action and bounded pseudo-time step/cache checks. Nonlinear RHS ratios are recorded without a decrease acceptance criterion; no production convergence result.',
    long_runs_started=False,frequency_frozen=True)
(suite/'analysis.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
with (suite/'summary.csv').open('w',newline='',encoding='utf-8-sig') as f:
    keys=list(cases[0]['values']);w=csv.writer(f);w.writerow(['case']+keys)
    for c in cases:w.writerow([c['case']['name']]+[c['values'][k] for k in keys])
print(json.dumps(dict(status=result['status'],cases=len(cases),diagnostic_records=result['diagnostic_records'],numeric_threshold_checks=result['numeric_threshold_checks'],MPI_comparisons=len(mpi),failures=failures),ensure_ascii=False))
if failures:raise SystemExit(1)
