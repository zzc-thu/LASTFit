"""Verify source plateau direction, monotonicity and strictly local changes."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np

OUT=R/'results/temperature_outlet_direction'
meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
base=json.loads((R/'results/temperature_outlet_c2/crossvalidation.json').read_text(encoding='utf8'))
records=[];unchanged=0
for name,panel in meta['panels'].items():
    assert panel['topology']['passed']
    assert panel['independent_geometry_registration']==base['panels'][name]['independent_geometry_registration']
    old=np.load(R/base['panels'][name]['native_source_file']);new=np.load(R/panel['native_source_file'])
    patches={p['component']:p for p in panel.get('terminal_direction_repairs',[])} if name=='Kopriva' else {}
    for key in old:
        if key not in patches:
            assert np.array_equal(old[key],new[key]);unchanged+=1;continue
        p=patches[key];a=old[key];b=new[key]
        if a[0,1]<a[-1,1]:a=a[::-1];b=b[::-1]
        assert np.array_equal(a[:p['unchanged_prefix_points']],b[:p['unchanged_prefix_points']])
        co=np.array(p['bridge_coefficients']);length=p['plateau_start_pixel_x']-p['bridge_start_pixel_x']
        t=np.linspace(0,1,1200);z=np.polynomial.polynomial.polyval(t,co)
        dz=np.polynomial.polynomial.polyval(t,np.arange(1,6)*co[1:])/length
        ddz=np.polynomial.polynomial.polyval(t,np.arange(2,6)*np.arange(1,5)*co[2:])/length**2
        direction=np.sign(z[-1]-z[0])
        assert np.min(direction*dz)>-1e-6
        assert z.min()>=min(z[0],z[-1])-1e-6 and z.max()<=max(z[0],z[-1])+1e-6
        assert abs(dz[-1])<1e-8 and abs(ddz[-1])<1e-8
        plateau=p['terminal_plateau'];assert len(plateau)>=3
        assert max(v['y'] for v in plateau)-min(v['y'] for v in plateau)<=.5
        # Native-centre plateaus are only resolved to raster precision. The
        # source-axis-parallel terminal is checked against every such centre.
        plateau_error=max(abs(v['z']-p['plateau_z']) for v in plateau)
        assert plateau_error<.6
        assert p['max_native_readout_deviation_pixels']<1.25
        g=panel['independent_geometry_registration'];aa=g['flow_axis_slope']
        j=len(b)-1
        while j>0 and b[j-1,0]>=p['plateau_start_pixel_x']:j-=1
        tail=b[j:]
        zz=tail[:,1]-aa*(tail[:,0]-50)
        assert np.ptp(zz)<1e-8
        records.append(dict(level=p['level'],reference=name,native_plateau_columns=[v['x'] for v in plateau],
            plateau_centre_max_deviation_pixels=plateau_error,
            bridge_max_native_deviation_pixels=p['max_native_readout_deviation_pixels'],
            terminal_physical_slope=0.,no_overshoot=True,no_extra_direction_change=True,
            bridge_end_first_derivative=dz[-1],bridge_end_second_derivative=ddz[-1],
            body_curve_before_patch_unchanged=True,
            endpoint_move_pixels=float(np.linalg.norm(a[-1]-b[-1]))))
assert len(records)==3 and unchanged==29
sha=lambda p:hashlib.sha256((R/p).read_bytes()).hexdigest()
assert sha('results/available_restart_audit/circular_cylinder_midspan.npz')=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
assert sha('cpc_new_CPCstyle_CPC_v4.tex')=='79ec4f9c9318fc295494b951ffed0a39fd3f7a3bc908df033d8fc938436b59cb'
assert sha('output/pdf/manuscript_v4_reused_results.pdf')=='8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'
record=dict(status='PASS_SOURCE_TERMINAL_DIRECTION_CHECKS',repaired_blue_tails=3,
    curves=records,unchanged_other_reference_components=unchanged,
    both_source_topologies_pass=True,source_geometry_maps_unchanged=True,
    green_reference_unchanged=True,CFD_field_unchanged=True,main_manuscript_unchanged=True,
    paper_pdf_unchanged=True,source_tolerances_not_CFD_errors=True,production_runs_launched=False)
(OUT/'direction_checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(record,ensure_ascii=False,indent=2))
