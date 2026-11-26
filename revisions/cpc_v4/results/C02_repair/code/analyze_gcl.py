"""Audit C02 measurements; never equate completion with exact preservation."""
from pathlib import Path
import json,csv,math,array,struct,hashlib,sys
case=Path(__file__).resolve().parents[1];v4=case.parents[1]
suite=case/'runs'/sys.argv[1]
meta=json.loads((suite/'run_manifest.json').read_text(encoding='utf-8-sig'))
assert meta['completed'] and len(meta['cases'])==25
gamma=1.4;p_inf=1/(gamma*6**2)
state=[1.,.4,.03,.02,p_inf/(gamma-1)+.5*(.4**2+.03**2+.02**2)]
names=['metric_identity_x','metric_identity_y','metric_identity_z','time_GCL','uniform_split_rhs',
       'uniform_central_rhs','metric_LF_dissipation','volume_time_derivative_error','integrated_uniform_drift','cofactor_analytic_relative_error','volume_analytic_relative_error','grid_flux_analytic_error','volume_time_five_point_error']
def read_metrics(path):
    result={}
    for name,region,rms,mx in csv.reader(path.open(encoding='utf-8')):
        value=dict(rms=float(rms),max=float(mx));assert all(math.isfinite(x) for x in value.values())
        result[(name,int(region))]=value
    assert len(result) in [27,39]
    return result
def dump(path):
    raw=path.read_bytes();dims=struct.unpack_from('<3i',raw)
    fields=array.array('d');fields.frombytes(raw[12:]);assert len(fields)==5*math.prod(dims)
    assert all(math.isfinite(x) for x in fields)
    return dims,fields
def comparison(p,q):
    dims,a=dump(p);dd,b=dump(q);assert dims==dd
    error=max(abs(x-y) for x,y in zip(a,b))
    scale=max(1.,max(map(abs,a)))
    return dict(max_abs=error,scaled_max=error/scale,byte_identical=p.read_bytes()==q.read_bytes())
records=[];table=[];failures=[];byname={};locations=[]
for c in meta['cases']:
    where=suite/c['name'];metrics=read_metrics(where/'metrics.csv')
    assert json.loads((where/'completed.json').read_text(encoding='utf-8'))['native_completed']
    dims,drift=dump(where/'final_drift.bin')
    for filename in ['initial_rhs.bin','final_drift.bin']:
        dims0,field=dump(where/filename)
        worst=max(range(len(field)),key=lambda i:abs(field[i]))
        component=worst%5+1;ii=(worst//5)%dims0[0];jj=(worst//(5*dims0[0]))%dims0[1];kk=worst//(5*dims0[0]*dims0[1])
        rad=-.6+ii*1.2/(dims0[0]-1) if c['model']==1 else (ii+.5)*1.2/dims0[0]
        locations.append(dict(case=c['name'],field=filename,component=component,i=ii+1,j=jj+1,k=kk+1,r=rad,eta=jj/(dims0[1]-1),zeta=2*math.pi*kk/dims0[2],max_abs=abs(field[worst]),wall_tangent_speed_regular=(.4*rad+.03)/math.sqrt(1+rad**2) if c['model']==1 else None))
    density=[];pressure=[]
    for k in range(0,len(drift),5):
        q=[state[j]+drift[k+j] for j in range(5)]
        density.append(q[0]);pressure.append((gamma-1)*(q[4]-sum(x*x for x in q[1:4])/(2*q[0])))
    bounds=dict(rho_min=min(density),p_min=min(pressure),rho_max_drift=max(abs(x-1) for x in density),p_max_drift=max(abs(x-p_inf) for x in pressure))
    assert bounds['rho_min']>0 and bounds['p_min']>0
    # This is an arithmetic-consistency check, not the strict GCL criterion.
    time_derivative=metrics['volume_time_derivative_error',1]
    if time_derivative['max']>1e-8:failures.append(dict(case=c['name'],reason='independent determinant-time derivative discrepancy',value=time_derivative))
    r=dict(case=c,grid=dims,metrics={f'{n}:region{r}':v for (n,r),v in metrics.items()},state_bounds=bounds)
    records.append(r);byname[c['name']]=r
    for (name,region),value in metrics.items():table.append(dict(case=c['name'],model=c['model'],moving=c['moving'],level=c['level'],ranks=c['np'],dtfactor=c['dtfactor'],quantity=name,region=region,**value))
with (suite/'metrics_summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
    out=csv.DictWriter(f,fieldnames=list(table[0]));out.writeheader();out.writerows(table)
with (suite/'dominant_error_locations.csv').open('w',encoding='utf-8-sig',newline='') as f:
    out=csv.DictWriter(f,fieldnames=list(locations[0]));out.writeheader();out.writerows(locations)
orders=[]
for model in [1,4]:
    for moving in [0,1]:
        for name in names:
            for region in [1,2,3]:
                values=[byname[f'm{model}_move{moving}_L{lev}_np1']['metrics'][f'{name}:region{region}']['rms'] for lev in [1,2,3]]
                p=[math.log(values[k]/values[k+1],2) if min(values[k:k+2])>1e-13 else None for k in [0,1]]
                orders.append(dict(model=model,moving=moving,quantity=name,region=region,coarse=values[0],medium=values[1],fine=values[2],p_coarse_medium=p[0],p_medium_fine=p[1]))
with (suite/'observed_orders.csv').open('w',encoding='utf-8-sig',newline='') as f:
    out=csv.DictWriter(f,fieldnames=list(orders[0]));out.writeheader();out.writerows(orders)
mpi=[]
for model in [1,4]:
    for moving in [0,1]:
        for level in [1,2,3]:
            for filename in ['initial_rhs.bin','final_drift.bin']:
                stem=f'm{model}_move{moving}_L{level}_np'
                diff=comparison(suite/(stem+'1')/filename,suite/(stem+'4')/filename)
                mpi.append(dict(model=model,moving=moving,level=level,field=filename,**diff))
                if diff['scaled_max']>1e-11:failures.append(dict(reason='MPI decomposition',**mpi[-1]))
time_step=comparison(suite/'m4_move1_L3_np1/final_drift.bin',suite/'m4_move1_L3_np1_dt_half/final_drift.bin')
flat=[]
for which,moving in [('affine_control_static',0),('affine_control_moving',1)]:
    folder=case/'runs'/which
    m=json.loads((folder/'run_manifest.json').read_text(encoding='utf-8-sig'));assert m['completed']
    assert m['production_sources']==meta['production_sources'],'Cartesian control used a different source revision'
    vals=read_metrics(folder/f'm1_move{moving}_L1_np1/metrics.csv')
    rec=dict(moving=moving,uniform_rhs=vals['uniform_split_rhs',1],drift=vals['integrated_uniform_drift',1],GCL=vals['time_GCL',1])
    flat.append(rec)
    if rec['uniform_rhs']['max']>1e-11 or rec['drift']['max']>1e-12:failures.append(dict(reason='Cartesian control',**rec))
for filename,expected in meta['production_sources'].items():
    assert hashlib.sha256((v4/'code/LASTFit_gcl_repair/src'/filename).read_bytes()).hexdigest()==expected
for filename,expected in meta['scientific_figures'].items():
    assert hashlib.sha256((v4/'Figure'/filename).read_bytes()).hexdigest()==expected
strict=all(r['metrics']['integrated_uniform_drift:region1']['max']<=1e-12 and r['metrics']['uniform_split_rhs:region1']['max']<=1e-11 and r['metrics']['time_GCL:region1']['max']<=1e-11 for r in records)
result=dict(measurement_status='COMPLETE' if not failures else 'MEASUREMENT_FAILURE',strict_free_stream_preservation='PASS' if strict else 'NOT_SATISFIED',strict_threshold=dict(uniform_rhs_max=1e-11,drift_max=1e-12,GCL_max=1e-11),native_cases=25,Cartesian_controls=flat,cases=records,observed_orders=orders,dominant_error_locations=locations,MPI_comparisons=mpi,time_step_half_comparison=time_step,failures=failures,production_code_changed=False,frequency_postprocessing_changed=False,interpretation='Taylor derivative consistency and discrete geometric/free-stream preservation are distinct properties. Nonzero spatial defects must not be relabelled as machine preservation.')
(suite/'analysis.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(measurement_status=result['measurement_status'],strict_free_stream_preservation=result['strict_free_stream_preservation'],cases=25,MPI_max=max(x['max_abs'] for x in mpi),dt_half_max=time_step['max_abs'],failures=failures),ensure_ascii=False))
if failures:raise SystemExit(1)
