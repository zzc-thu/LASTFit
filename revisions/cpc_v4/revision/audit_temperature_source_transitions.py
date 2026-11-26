"""Independent source-position, geometry, topology and frozen-data checks."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv
from crossvalidate_temperature_panels import physical,topology

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    out=R/'results/temperature_transition_review'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    fits=[];wall=[]
    parent=json.loads((R/'results/temperature_local_review/crossvalidation.json').read_text(encoding='utf8'))
    for r in meta['transition_repairs']:
        assert r['CFD_used'] is False
        if 'fit' not in r:continue
        f=r['fit'];k=np.array(f['source_knots']);co=np.array(f['source_controls'])
        obs=np.array(f['native_observations']);w=np.array(f['observation_weights'])
        t=np.linspace(0,f['source_length'],len(obs));err=np.linalg.norm(basis(t,k)@co-obs,axis=1)
        strong=w>.9;edge=(w>.3)&(w<.9)
        assert err[strong].max()<1.8 and np.quantile(err[strong],.95)<1.3
        assert abs(float(err[strong].max())-f['source_centre_max_pixels'])<1e-8
        if edge.any():assert err[edge].max()<2.0
        assert f['body_join_C2_error']<1e-7 and not f['end_slope_prescribed']
        tt=np.linspace(1e-6,k[-1]-1e-6,12000);dt=deriv(tt,k,order=1)@co
        assert np.min(np.linalg.norm(dt,axis=1))>.09
        g=meta['panels'][r['reference']]['independent_geometry_registration']
        if f.get('source_window_direction_constraint') is not None:
            td=np.linspace(1e-6,k[-1]-8,12000);dd=deriv(td,k,order=1)@co
            signed=f['source_window_direction_constraint']*(dd[:,1]-g['flow_axis_slope']*dd[:,0])
            assert signed.max()<1e-5
        if f['source_boundary'] is not None:
            m,b=f['source_boundary'];assert abs(co[0,0]-m*co[0,1]-b)<1e-7
        fits.append(dict(reference=r['reference'],level=r['level'],kind=r['kind'],
            max_centre_pixels=float(err[strong].max()),edge_estimate_points=int(edge.sum()),
            max_edge_estimate_pixels=float(err[edge].max()) if edge.any() else None,
            min_native_parametric_speed=float(np.min(np.linalg.norm(dt,axis=1)))))
        if r['kind'].startswith('wall_'):
            old=np.load(R/parent['panels'][r['reference']]['native_source_file'])[r['component']]
            oldend=old[np.argmin(np.linalg.norm(old[[0,-1]]-co[0],axis=1))* (len(old)-1)]
            assert co[0,1]<oldend[1]
            wall.append(dict(level=r['level'],previous_end=oldend.tolist(),revised_end=co[0].tolist(),
                restored_native_y_span_pixels=float(oldend[1]-co[0,1])))
    assert len(wall)==3 and len(fits)==32
    common=np.load(out/'reference_curves_common_coordinates.npz')
    for name,panel in meta['panels'].items():
        z=np.load(R/panel['native_source_file']);paths={key:z[key] for key in z.files}
        assert len(paths)==16 and sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        assert topology(paths,panel['independent_geometry_registration'])['passed']
        assert panel['independent_geometry_registration']==parent['panels'][name]['independent_geometry_registration']
        for key,p in paths.items():
            e=panel['branch_assignment'][key];tag=f"{name}_T{e['level']:.2f}_{e['branch']}"
            assert np.array_equal(common[tag],physical(p,panel['independent_geometry_registration']))
    guard=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for path,expected in guard.items():assert sha(R/path)==expected,path
    exports={}
    for stem in ['cylinder_temperature_threeway_source_refined_preview','cylinder_temperature_threeway_source_refined_outlet',
                 'cylinder_temperature_wall_source_refined','cylinder_temperature_shock_source_refined']:
        for ext in ['png','pdf','svg']:
            p=R/'figures_new/short_completion'/f'{stem}.{ext}';assert p.stat().st_size>1000
            exports[str(p.relative_to(R))]=sha(p)
            if ext=='pdf':
                with fitz.open(p) as doc:
                    assert len(doc)==1
                    assert all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in p.read_text(encoding='utf8')
    report=dict(status='PASS_SOURCE_VISIBLE_TRANSITIONS_REVIEW',fit_checks=fits,restored_wall_ends=wall,
        source_position_metrics_are_digitisation_only=True,source_edge_estimates_are_not_direct_centres=True,
        parent_source_and_paper_sha256=guard,export_sha256=exports,
        source_registration_changed=False,CFD_values_modified=False,paper_replaced=False,production_runs_launched=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],source_visual_QA=True,independent_audit='checks.json')
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],restored_wall_ends=wall,source_only_fits=len(fits)),ensure_ascii=False))

if __name__=='__main__':main()
