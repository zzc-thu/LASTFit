from pathlib import Path
import array,csv,json,math,struct,sys
R=Path(__file__).resolve().parents[1];suite=R/'results/production_preflight'/sys.argv[1]
records=json.loads((suite/'run_records.json').read_text(encoding='utf-8-sig'))
assert len(records)==8 and all(r['exit_code']==0 and r['time_steps']==0 for r in records)
def read(path):
    data=path.read_bytes();dims=struct.unpack_from('<3i',data);a=array.array('d');a.frombytes(data[12:])
    nx,ny,nz=dims;assert len(a)==14*nx*ny*nz+3*nx*nz
    assert all(math.isfinite(v) for v in a)
    return dims,a
cases=[];comparisons=[];failures=[]
for r in records:
    name=r['case'];dims,a=read(suite/name/'preflight_fields.bin');nx,ny,nz=dims;n=nx*ny*nz
    scalar=lambda c:a[c:14*n:14]
    jmin=min(scalar(8));rhomin=min(scalar(3));rhomom=a
    pmin=float('inf');spacings=[]
    cfg=(suite/name/'Config.cfg').read_text(encoding='ascii')
    import re
    gamma=float(re.search(r'(?im)^\s*Gamma\s*=\s*([-+\d.eEdD]+)',cfg)[1].replace('d','e').replace('D','e'))
    for p in range(n):
        offset=14*p;rho=a[offset+3];mom=a[offset+4:offset+7];energy=a[offset+7]
        pressure=(gamma-1)*(energy-.5*sum(v*v for v in mom)/rho)
        pmin=min(pmin,pressure)
    for k in range(nz):
        for i in range(nx):
            lo=14*(k*ny*nx+i);hi=lo+14*nx
            spacings.append(math.sqrt(sum((a[hi+c]-a[lo+c])**2 for c in range(3))))
    hmin=min(a[14*n::3]);herror=float(next(v['min_rank_value'] for v in csv.DictReader((suite/name/'preflight.csv').open()) if v['quantity']=='head_distribution_error'))
    if min(jmin,rhomin,pmin,hmin,min(spacings))<=0 or herror>1e-14:failures.append(name)
    cases.append(dict(case=name,grid=dims,steps=0,J_min=jmin,rho_min=rhomin,p_min=pmin,H_min=hmin,
                      first_wall_spacing_min=min(spacings),first_wall_spacing_max=max(spacings),head_distribution_error=herror))
for kind in ['cylinder','cone','parabola','hifire_compact']:
    dims,a=read(suite/(kind+'_np1')/'preflight_fields.bin');other,b=read(suite/(kind+'_np4')/'preflight_fields.bin')
    assert dims==other;n=math.prod(dims);rows=[]
    for c in range(17):
        aa=a[c:14*n:14] if c<14 else a[14*n+c-14::3]
        bb=b[c:14*n:14] if c<14 else b[14*n+c-14::3]
        difference=max(abs(x-y) for x,y in zip(aa,bb));scale=max(1.,max(abs(x) for x in aa));relative=difference/scale
        rows.append(dict(field=c,max_abs=difference,scale=scale,relative=relative))
        if relative>1e-10:failures.append(dict(case=kind,field=c,relative=relative))
    comparisons.append(dict(case=kind,fields=rows))
maximum=max(v['relative'] for c in comparisons for v in c['fields'])
sentence=(f'All eight configurations give finite positive physical Jacobians and admissible projected states. '
          f'The maximum field-scaled one/four-rank difference is ${maximum:.3e}$; no time advancement or convergence claim is made.')
mantissa,exponent=f'{maximum:.3e}'.split('e')
sentence=sentence.replace(f'${maximum:.3e}$',f'${mantissa}\\times10^{{{int(exponent)}}}$')
result=dict(status='PASS' if not failures else 'FAIL',cases=cases,MPI_field_comparisons=comparisons,maximum_scaled_MPI_difference=maximum,
            failures=failures,manuscript_sentence=sentence,scope='Eight zero-step initialization/residual preflights and 17-field MPI comparisons; not production convergence.')
(suite/'analysis.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
with (suite/'summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(cases[0]));w.writeheader();w.writerows(cases)
print(json.dumps(dict(status=result['status'],cases=len(cases),MPI_comparisons=len(comparisons)*17,maximum_scaled_MPI_difference=maximum,failures=failures),ensure_ascii=False))
if failures:raise SystemExit(1)
