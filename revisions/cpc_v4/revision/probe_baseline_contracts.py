"""Isolated algebra and stored-input comparisons, not production CFD tests."""
from pathlib import Path
import sys,json,struct,hashlib
from fractions import Fraction as F
sys.path.insert(0,r'F:\article\博士\cpc\cpc_v3_work_materials_20261011\figure_revision\python_packages')
import numpy as np
root=Path(__file__).resolve().parents[1]
base=root/'code/LASTFit_dd59ee8e59a3_baseline'

def records(path):
    out=[]
    with path.open('rb') as f:
        while True:
            n=f.read(4)
            if not n:break
            n=struct.unpack('<i',n)[0];data=f.read(n);tail=struct.unpack('<i',f.read(4))[0]
            assert len(data)==n==tail
            out.append(np.frombuffer(data,dtype='<f8').copy())
    return out

nl=records(base/'example/parabolic_nonlinear/restart/SF_Results00000.flowsfg')
ln=records(base/'example/parabolic_lns/restart/SF_Results00000.flowsfg')
results=[]
for i,(a,b) in enumerate(zip(nl,ln)):
    shape=(5,87,51,14) if i==0 else (87,51,14)
    a,b=a.reshape(shape,order='F'),b.reshape(shape,order='F')
    own=(slice(None),slice(3,84),slice(1,50),slice(3,11)) if i==0 else (slice(3,84),slice(1,50),slice(3,11))
    a,b=a[own],b[own];finite=np.isfinite(a)&np.isfinite(b)
    results.append(dict(record=i+1,field=['Ucons','x','y','z'][i],owned_finite_a=bool(np.isfinite(a).all()),owned_finite_b=bool(np.isfinite(b).all()),max_absolute_difference=float(np.max(np.abs(a[finite]-b[finite]))),relative_L2_difference=float(np.linalg.norm(a[finite]-b[finite])/max(np.linalg.norm(a[finite]),1e-300))))
na=nl[0].reshape((5,87,51,14),order='F')[:,3:84,1:50,3:11]
la=ln[0].reshape((5,87,51,14),order='F')[:,3:84,1:50,3:11]
phys=[]
for label,a in [('NS_seed',na),('LNS_base',la)]:
    rho=a[0];pressure=.4*(a[4]-.5*np.sum(a[1:4]**2,axis=0)/rho)
    phys.append(dict(label=label,min_density=float(np.nanmin(rho)),min_pressure=float(np.nanmin(pressure)),interior_finite=bool(np.isfinite(a).all())))

alpha=F(-6)
up=[(-1+alpha/12)/60,(9-alpha/2)/60,(-45+5*alpha/4)/60,-5*alpha/180,(45+5*alpha/4)/60,(-9-alpha/2)/60,(1+alpha/12)/60]
bc=[F(-25,12),F(4),F(-3),F(4,3),F(-1,4)]
x0=F(1,2)
ns=sum(c*(x0+m)**6 for c,m in zip(up,range(-3,4)))
ad=sum(c*(x0+m)**6 for c,m in zip(bc,range(5)))
assert ns!=ad
beta=1.4*6**2;pinf=1/beta;sigma=.25;mn=.3;rho=1.
outlet=dict(M=6,gamma=1.4,p_inf=pinf,target_in_code=pinf*beta,target_ratio=beta,example_local_normal_mach=mn,pressure_at_far_field=pinf,example_L5_at_p_equals_pinf=sigma*(1-mn**2)*(pinf-1)/rho,pressure_derivative_of_relaxation=sigma*(1-mn**2)/rho,scope='Direct evaluation of the baseline scalar relaxation expression, not a full boundary or flow-field run.')
result=dict(scope='Read-only selected-commit input comparison and isolated algebra. No solver compiled/run; no Taylor-test or convergence result.',compact_flow_record_counts=dict(NS=len(nl),LNS=len(ln)),compact_flow_record_bytes=dict(NS=[a.nbytes for a in nl],LNS=[a.nbytes for a in ln]),compact_baseflow_records=results,compact_primitive_bounds=phys,polar_stencil_counterexample=dict(function='f(r)=r^6 (even scalar continuation), first owned point r=1/2, computational spacing 1',NS_ModelType_2_3_4_upwind=float(ns),active_tangent_left_closure=float(ad),difference=float(ad-ns),conclusion='Different discrete stencils; both use the exact supplied coefficients. This is not a statement about resolved-grid accuracy.'),outlet_relaxation=outlet)
(root/'revision/baseline_audit/isolated_contract_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False))
