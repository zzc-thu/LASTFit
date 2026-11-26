"""Audit native results with declared Taylor intervals and pointwise MPI checks."""
from pathlib import Path
import sys,json,csv,math,struct,array,hashlib
root=Path(__file__).resolve().parents[1]
v4=root.parents[1]
suite=v4/'results/operator_taylor'/sys.argv[1]
metadata=json.loads((suite/'suite_metadata.json').read_text(encoding='utf-8-sig'))
assert metadata['completed'],'Native runner did not finish all cases'
regions={1:'R_all',2:'R_outlet',3:'R_pole_or_left',4:'R_wall',5:'A_all',6:'A_pole_or_left',7:'Q_projected',8:'R_rho',9:'R_rhou',10:'R_rhov',11:'R_rhow',12:'R_rhoE'}
directions={1:'Q',2:'H',3:'V',4:'Q+H+V',5:'upstream+material_time'}
failures=[];details=[];case_results=[]
def norm(v):return math.sqrt(math.fsum(x*x for x in v)/max(1,len(v)))
def read_dump(path):
    raw=path.read_bytes();dims=struct.unpack_from('<3i',raw)
    a=array.array('d');a.frombytes(raw[12:]);n=5*math.prod(dims)
    assert len(a)==n+dims[0]*dims[2]
    return dims,a[:n],a[n:]
for case in metadata['cases']:
    path=suite/case['name']
    rows=list(csv.DictReader((path/'taylor.csv').open()))
    assert len(rows)==5*8*12,(case,len(rows))
    _,f0,a0=read_dump(path/'base.bin')
    flow_scale=max(1.,norm(f0));shock_scale=max(1.,norm(a0))
    for d in range(1,6):
        for reg in range(1,13):
            seq=sorted([r for r in rows if int(r['direction'])==d and int(r['region'])==reg],key=lambda r:int(r['step']))
            vals={key:[float(r[key]) for r in seq] for key in ['a','E0_AD','E1','E2','J_norm']}
            assert all(math.isfinite(z) for values in vals.values() for z in values)
            e0=max(vals['E0_AD']);jn=vals['J_norm'][0]
            scale=shock_scale if reg in [5,6] else flow_scale
            if reg==7:scale=10.
            # The rounding allowance is fixed by the base function scale and
            # primal evaluation discrepancy, never fitted to the remainder.
            floor=max(2000*sys.float_info.epsilon*scale,50*e0)
            status='PASS';p1=None;p2=None;interval=None
            if e0>1e-10*scale:
                status='FAIL_E0'
            elif max(vals['E2'][:3])<=floor:
                status='ROUNDING_OR_LINEAR'
            else:
                # Prescribed interval a=1..1e-2. If its final point is already
                # at rounding, use the first decade a=1..1e-1, not a best fit.
                end=2 if vals['E2'][2]>floor else 1
                interval=[vals['a'][0],vals['a'][end]]
                if min(vals['E2'][0],vals['E2'][end],vals['E1'][0],vals['E1'][end])<=0:
                    status='FAIL_NONPOSITIVE'
                else:
                    p1=math.log(vals['E1'][0]/vals['E1'][end])/math.log(vals['a'][0]/vals['a'][end])
                    p2=math.log(vals['E2'][0]/vals['E2'][end])/math.log(vals['a'][0]/vals['a'][end])
                    if not(.85<=p1<=1.15 and 1.8<=p2<=2.2):status='FAIL_ORDER'
            entry=dict(case=case['name'],direction=directions[d],region=regions[reg],status=status,E0_AD=e0,J_norm=jn,roundoff_allowance=floor,p_E1=p1,p_E2=p2,fit_interval=interval,E2_at_1=vals['E2'][0],E2_at_1e_2=vals['E2'][2],E2_at_1e_7=vals['E2'][-1])
            details.append(entry)
            if status.startswith('FAIL'):failures.append(entry)
    eq=list(csv.DictReader((path/'equivalence.csv').open()))
    eqmax=max(float(x['rms']) for x in eq)
    if eqmax>1e-10*max(flow_scale,shock_scale):failures.append(dict(case=case['name'],failure='production/primal E0',value=eqmax))
    outlet=next(csv.DictReader((path/'outlet_contract.csv').open()))
    if max(float(outlet[k]) for k in ['equilibrium_max_abs','relaxation_max_error','supersonic_pass_through_max_error','ALE_relaxation_max_error','ALE_supersonic_pass_through_max_error'])>1e-12:failures.append(dict(case=case['name'],failure='outlet contract',value=outlet))
    if float(outlet['baseline_equilibrium_violation'])<1e-6:failures.append(dict(case=case['name'],failure='baseline negative control was not effective'))
    lns=list(csv.reader((path/'lns_entry.csv').open()))
    assert len(lns)==2
    lnsmax=max(float(x) for row in lns for x in row[1:])
    if lnsmax>1e-9:failures.append(dict(case=case['name'],failure='LNS entry',value=lnsmax))
    coverage=next(csv.DictReader((path/'coverage.csv').open()))
    if case['high'] and float(coverage['supersonic_points'])<=0:failures.append(dict(case=case['name'],failure='supersonic branch not covered'))
    if not case['high'] and float(coverage['subsonic_points'])<=0:failures.append(dict(case=case['name'],failure='subsonic branch not covered'))
    if case['model']==1 and float(coverage['zero_Uxi_points'])<=0:failures.append(dict(case=case['name'],failure='zero contravariant velocity not covered'))
    if float(coverage['min_abs_J'])<=0 or float(coverage['min_rho_or_p'])<=0:failures.append(dict(case=case['name'],failure='inadmissible base fixture'))
    polar=None
    if case['model']!=1:
        polar=next(csv.DictReader((path/'polar_contract.csv').open()))
        if max(float(polar[k]) for k in ['even_half_turn_max_error','odd_half_turn_max_error'])>1e-12 or float(polar['legacy_one_sided_stencil_gap'])<1e-3:failures.append(dict(case=case['name'],failure='polar contract',value=polar))
    smoke=next(csv.DictReader((path/'stage_smoke.csv').open()))
    assert all(math.isfinite(float(v)) for v in smoke.values())
    if float(smoke['rho_min'])<=0 or float(smoke['H_min'])<=0:failures.append(dict(case=case['name'],failure='stage admissibility',value=smoke))
    primary=[x for x in details if x['case']==case['name'] and x['direction']=='Q+H+V' and x['region'] in ['R_all','A_all']]
    case_results.append(dict(case=case,production_E0_max=eqmax,LNS_entry_max=lnsmax,coverage=coverage,outlet=outlet,polar=polar,stage_smoke=smoke,primary=primary))

decomposition=[]
selected_names={c['name'] for c in metadata['cases']}
for model in [1,4]:
    for high in [0,1]:
        stem=f'model{model}_{"high" if high else "low"}'
        for nproc in ([2,4] if high==0 else [4]):
            if f'{stem}_np1' not in selected_names or f'{stem}_np{nproc}' not in selected_names:
                continue
            for filename in ['base.bin','joint_jvp.bin']:
                d,rf,af=read_dump(suite/f'{stem}_np1'/filename)
                dd,rg,ag=read_dump(suite/f'{stem}_np{nproc}'/filename);assert d==dd
                rmax=max(abs(x-y) for x,y in zip(rf,rg));amax=max(abs(x-y) for x,y in zip(af,ag))
                rscale=max(1.,max(map(abs,rf)));ascale=max(1.,max(map(abs,af)))
                rrel=norm([x-y for x,y in zip(rf,rg)])/max(1.,norm(rf))
                arel=norm([x-y for x,y in zip(af,ag)])/max(1.,norm(af))
                item=dict(model=model,high=high,ranks=nproc,file=filename,R_max_abs=rmax,A_max_abs=amax,R_relative_rms=rrel,A_relative_rms=arel)
                decomposition.append(item)
                if rmax>1e-10*rscale or amax>1e-10*ascale:failures.append(dict(failure='MPI decomposition',**item))

for filename,expected in metadata['source_sha256'].items():
    actual=hashlib.sha256((root/filename).read_bytes()).hexdigest()
    if actual!=expected:failures.append(dict(failure='source changed',file=filename))
for filename,expected in metadata['figures_before'].items():
    if hashlib.sha256((v4/'Figure'/filename).read_bytes()).hexdigest()!=expected:failures.append(dict(failure='scientific figure changed',file=filename))
summary=dict(status='PASS' if not failures else 'FAIL',baseline=metadata['baseline'],native_cases=len(case_results),direction_region_checks=len(details),native_taylor_evaluations=len(case_results)*5*8,acceptance_intervals='a=1..0.01; a=1..0.1 only if 0.01 reaches predetermined roundoff allowance',E1_order_bounds=[.85,1.15],E2_order_bounds=[1.8,2.2],cases=case_results,decomposition=decomposition,failures=failures,validation_boundary='Compiled native local operator and BC tests plus one RK4 stage smoke per fixture; no production convergence, reflection-amplitude study, time-accuracy study or performance claim.',frequency_postprocessing_unchanged=True)
(suite/'analysis.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
with (suite/'taylor_orders.csv').open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.DictWriter(f,fieldnames=list(details[0]));writer.writeheader();writer.writerows(details)
print(json.dumps(dict(status=summary['status'],cases=len(case_results),checks=len(details),failures=failures),ensure_ascii=False))
if failures:sys.exit(1)
