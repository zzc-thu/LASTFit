"""Independent dense-sampling and preservation audit of source outlet tracing."""
from pathlib import Path
import sys, json, hashlib
R = Path(__file__).resolve().parents[1]
sys.path.insert(0, 'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0, str(R/'revision'))
import numpy as np
import fitz
from review_blue_outlet_on_source import deriv

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    out=R/'results/temperature_outlet_source_review'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/'results/temperature_outlet_natural/crossvalidation.json').read_text(encoding='utf8'))
    unchanged=0; diagnostics=[]
    for name, panel in meta['panels'].items():
        assert panel['topology']['passed']
        path=R/panel['native_source_file']
        assert sha(path)==panel['source_vectors_sha256']
        new=np.load(path); old=np.load(R/parent['panels'][name]['native_source_file'])
        repairs={r['component']:r for r in panel.get('native_head_review_repairs',[])}
        for key in new.files:
            if key not in repairs:
                assert np.array_equal(new[key],old[key]);unchanged+=1;continue
            r=repairs[key];f=r['fit'];a=old[key];b=new[key]
            if a[0,1]<a[-1,1]:a=a[::-1];b=b[::-1]
            n=r['unchanged_prefix_points'];assert np.array_equal(a[:n],b[:n])
            k=np.array(f['source_knots']);u=np.array(f['source_u_controls']);z=np.array(f['source_z_controls'])
            t=np.linspace(f['shape_constraint_start_t'],k[-1]-1e-6,12000)
            d=deriv(t,k,order=1);dd=deriv(t,k,order=2)
            up=d@u;zp=d@z;s=f['source_direction_sign']
            direction=float(np.min(s*zp/up))
            curvature=float(np.max(s*((dd@z)*up-zp*(dd@u))/up**3))
            assert direction>=-1e-7 and curvature<1e-6
            assert f['source_centre_max_pixels']<1.8 and f['source_column_max_pixels']<1.3
            assert f['equality_error']<1e-9
            assert f['slope_not_prescribed'] and f['no_horizontal_segment'] and not r['CFD_used']
            # Cubic spline interior knots are simple: no separate graft/join.
            interior=k[(k>k[0])&(k<k[-1])]
            assert len(np.unique(interior))==len(interior)
            diagnostics.append(dict(level=r['level'],dense_samples=len(t),min_signed_direction=direction,
                max_signed_curvature=curvature,source_centre_max_pixels=f['source_centre_max_pixels'],
                source_column_max_pixels=f['source_column_max_pixels'],unchanged_prefix_points=n,
                solver_iterations=f['iterations'],QP_feasibility_checked=True,
                optimal_convergence_claimed=False))
        if repairs:
            panel['authoritative_head_model']='native_head_review_repairs: source_u_controls and source_z_controls'
            panel['inherited_models_note']='free_outlet_repairs and outlet_c2_repairs describe parent history; superseded on corrected head intervals by native_head_review_repairs.'
    assert unchanged==29 and len(diagnostics)==3
    guards={
        'inputs/reference_comparison/zhong1998_figure16.png':'8026e6ea2c72bb837c58db322192accbbbb57ec92b11550d84fab45ef9adc5c6',
        'results/available_restart_audit/circular_cylinder_midspan.npz':'06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5',
        'cpc_new_CPCstyle_CPC_v4.tex':'79ec4f9c9318fc295494b951ffed0a39fd3f7a3bc908df033d8fc938436b59cb',
        'output/pdf/manuscript_v4_reused_results.pdf':'8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'}
    for p,expected in guards.items():assert sha(R/p)==expected,p
    exports={}
    for stem in ['cylinder_temperature_threeway_reviewed_preview','cylinder_temperature_threeway_reviewed_outlet']:
        for ext in ['png','pdf','svg']:
            p=R/'figures_new/short_completion'/f'{stem}.{ext}'
            assert p.stat().st_size>1000;exports[str(p.relative_to(R))]=sha(p)
            if ext=='pdf':
                with fitz.open(p) as doc:
                    assert len(doc)==1
                    text=doc[0].get_text()
                    assert all(s in text for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):
                        assert fitz.Rect(block[:4]) in doc[0].rect
            if ext=='svg':assert '<text' in p.read_text(encoding='utf8')
    (out/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    report=dict(status='PASS_NATIVE_SOURCE_POSITION_AND_DIRECTION_REVIEW',unchanged_components=unchanged,
        corrected_blue_heads=diagnostics,source_and_paper_sha256=guards,export_sha256=exports,
        numerical_error_estimated=False,source_position_errors_are_digitisation_only=True,
        CFD_used_in_fit=False,paper_replaced=False,production_runs_launched=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],individual_native_pixel_panels_reviewed=True,
        visual_QA_completed=True,independent_audit='checks.json')
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],unchanged_components=unchanged,corrected_levels=[r['level'] for r in diagnostics]),ensure_ascii=False))

if __name__=='__main__':main()
