"""Audit source-driven curves after withdrawing imposed horizontal tails."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as h
import numpy as np

OUT=R/'results/temperature_outlet_natural'
meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
parent=json.loads((R/'results/temperature_outlet_c2/crossvalidation.json').read_text(encoding='utf8'))
record=[];unchanged=0
for name,panel in meta['panels'].items():
    assert panel['topology']['passed']
    assert panel['independent_geometry_registration']==parent['panels'][name]['independent_geometry_registration']
    old=np.load(R/parent['panels'][name]['native_source_file']);new=np.load(R/panel['native_source_file'])
    repairs={p['component']:p for p in panel.get('free_outlet_repairs',[])} if name=='Kopriva' else {}
    for key in old.files:
        if key not in repairs:
            assert np.array_equal(old[key],new[key]);unchanged+=1;continue
        repair=repairs[key];fit=repair['fit']
        assert not fit['horizontal_piece_attached'] and not fit['outlet_slope_fixed'] and not fit['outlet_height_fixed']
        assert fit['one_U_turn'] and fit['equality_max']<1e-7
        assert repair['final_source_max_pixels']<1.8
        assert fit['direct_native_column_max_pixels']<1.25
        a=old[key];b=new[key]
        if a[0,1]<a[-1,1]:a=a[::-1];b=b[::-1]
        count=repair['source_prefix_unchanged_points'];assert np.array_equal(a[:count],b[:count])
        g=panel['independent_geometry_registration']
        frame_error=abs(b[-1,0]-g['outlet_shear']*b[-1,1]-g['outlet_intercept'])
        assert frame_error<1e-7
        # A single cubic spline represents the local U, with only simple
        # interior knots. There is no terminal sub-piece, slope switch or graft.
        knots=np.array(fit['spline_knots']);interior=knots[4:-4]
        assert len(interior)==len(np.unique(interior))
        co=np.array(fit['spline_control_points']);end=knots[-1];eps=.005
        second=(h.basis(np.array([end]),knots)-2*h.basis(np.array([end-eps]),knots)+h.basis(np.array([end-2*eps]),knots))@co/eps**2
        assert np.linalg.norm(second)<1e-5
        assert abs(fit['endpoint_physical_slope'])>1e-5
        record.append(dict(reference=name,level=repair['level'],single_source_driven_spline=True,
            no_attached_horizontal_piece=True,no_fixed_exit_tangent=True,body_prefix_unchanged=True,
            source_max_pixels=repair['final_source_max_pixels'],source_rms_pixels=repair['final_source_rms_pixels'],
            direct_source_column_max_pixels=fit['direct_native_column_max_pixels'],
            source_frame_error_pixels=float(frame_error),natural_end_curvature_norm=float(np.linalg.norm(second)),
            original_source_trend_retained=True))
assert len(record)==3 and unchanged==29
sha=lambda p:hashlib.sha256((R/p).read_bytes()).hexdigest()
assert sha('results/available_restart_audit/circular_cylinder_midspan.npz')=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
assert sha('inputs/reference_comparison/zhong1998_figure16.png')=='8026e6ea2c72bb837c58db322192accbbbb57ec92b11550d84fab45ef9adc5c6'
assert sha('cpc_new_CPCstyle_CPC_v4.tex')=='79ec4f9c9318fc295494b951ffed0a39fd3f7a3bc908df033d8fc938436b59cb'
assert sha('output/pdf/manuscript_v4_reused_results.pdf')=='8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'
result=dict(status='PASS_SOURCE_DRIVEN_NO_FLAT_GRAFT_CHECKS',blue_U_branches_refitted=3,other_components_unchanged=unchanged,
    curves=record,topologies_passed=True,independent_source_geometry_unchanged=True,
    natural_end_curvature_is_not_horizontal_slope=True,source_position_constraints_are_not_CFD_error_estimates=True,
    original_image_unchanged=True,green_reference_unchanged=True,CFD_field_unchanged=True,
    main_tex_and_pdf_unchanged=True,production_runs_launched=False)
(OUT/'fit_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=False,indent=2))
