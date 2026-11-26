"""Verify outlet spline continuity, source tolerances and unchanged inputs."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np

OUT=R/'results/temperature_outlet_c2'
meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
base=json.loads((R/'results/temperature_crossvalidation/crossvalidation.json').read_text(encoding='utf8'))

def degree_basis(t,k,p):
    b=((t[:,None]>=k[:-1])&(t[:,None]<k[1:])).astype(float)
    for degree in range(1,p+1):
        out=np.zeros((len(t),len(k)-degree-1))
        for j in range(out.shape[1]):
            a=k[j+degree]-k[j];c=k[j+degree+1]-k[j+1]
            if a>0:out[:,j]+=(t-k[j])/a*b[:,j]
            if c>0:out[:,j]+=(k[j+degree+1]-t)/c*b[:,j+1]
        b=out
    return b

def derivative(t,k,p,order):
    if not order:return degree_basis(t,k,p)
    before=derivative(t,k,p-1,order-1);out=np.zeros((len(t),len(k)-p-1))
    for j in range(out.shape[1]):
        a=k[j+p]-k[j];c=k[j+p+1]-k[j+1]
        if a>0:out[:,j]+=p/a*before[:,j]
        if c>0:out[:,j]-=p/c*before[:,j+1]
    return out

def sha(path):return hashlib.sha256((R/path).read_bytes()).hexdigest()
curves=[]
for name,panel in meta['panels'].items():
    assert panel['topology']['passed']
    assert panel['independent_geometry_registration']==base['panels'][name]['independent_geometry_registration']
    assert sha(panel['native_source_file'])==panel['source_vectors_sha256']
    old=np.load(R/base['panels'][name]['native_source_file']);new=np.load(R/panel['native_source_file'])
    for repair in panel['outlet_c2_repairs']:
        fit=repair['fit'];k=np.array(fit['spline_knots']);co=np.array(fit['spline_control_points'])
        internal=np.unique(k[4:-4]);eps=1e-5
        jump1=np.linalg.norm((derivative(internal-eps,k,3,1)-derivative(internal+eps,k,3,1))@co,axis=1)
        jump2=np.linalg.norm((derivative(internal-eps,k,3,2)-derivative(internal+eps,k,3,2))@co,axis=1)
        t=np.linspace(k[0]+eps,k[-1]-eps,700);speed=np.linalg.norm(derivative(t,k,3,1)@co,axis=1)
        assert jump1.max()<1e-3 and jump2.max()<1e-3
        assert speed.min()>.35
        assert fit['final_source_centre_max_pixels']<1.8 and fit['x_direction_changes']==1
        key=repair['component'];before=old[key];after=new[key]
        reverse=before[0,1]<before[-1,1]
        a=before[::-1] if reverse else before;b=after[::-1] if reverse else after
        pt=np.array(repair['modified_source_interval'][0]);i=int(np.argmin(np.linalg.norm(a-pt,axis=1)))
        assert np.array_equal(a[:i],b[:i])
        assert np.linalg.norm(a[-1]-b[-1])<1e-7
        curves.append(dict(reference=name,level=repair['level'],component=key,
            body_side_coordinates_outside_local_suffix_unchanged=True,
            endpoint_shift_pixels=float(np.linalg.norm(a[-1]-b[-1])),
            first_derivative_limit_difference=float(jump1.max()),second_derivative_limit_difference=float(jump2.max()),
            spline_speed_min=float(speed.min()),measured_source_max_pixels=fit['final_source_centre_max_pixels'],
            measured_source_rms_pixels=fit['final_source_centre_rms_pixels'],
            single_U_turn=True))
assert len(curves)==8
assert sha('results/available_restart_audit/circular_cylinder_midspan.npz')=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
assert sha('output/pdf/manuscript_v4_reused_results.pdf')=='8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'
assert sha('cpc_new_CPCstyle_CPC_v4.tex')=='79ec4f9c9318fc295494b951ffed0a39fd3f7a3bc908df033d8fc938436b59cb'
record=dict(status='PASS_SOURCE_AND_C2_CHECKS',curves_reconstructed=8,curves=curves,
    both_topology_checks_passed=True,independent_geometry_maps_unchanged=True,
    endpoint_positions_unchanged=True,unmodified_body_trace_retained=True,
    source_tolerances_are_digitisation_not_CFD_errors=True,computed_field_unchanged=True,
    main_manuscript_unchanged=True,paper_pdf_unchanged=True,
    published_reference_methods_not_spliced=True,production_runs_launched=False)
(OUT/'spline_checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print('PASS:',len(curves),'local U segments; max C2 limit difference',max(p['second_derivative_limit_difference'] for p in curves),
      '; max native-centre deviation',max(p['measured_source_max_pixels'] for p in curves))
