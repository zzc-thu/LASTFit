"""Independent whole-U, source-frame, topology and frozen-computed-field audit."""
from pathlib import Path
import sys,json,hashlib,csv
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
    out=R/'results/temperature_outlet_normal_preview'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    repairs={(r['reference'],r['component']):r for r in meta['whole_outlet_repairs']}
    common=np.load(out/'reference_curves_common_coordinates.npz');records=[];unchanged=0
    for name,panel in meta['panels'].items():
        new=np.load(R/panel['native_source_file']);old=np.load(R/parent['panels'][name]['native_source_file'])
        g=panel['independent_geometry_registration'];assert g==parent['panels'][name]['independent_geometry_registration']
        assert len(new.files)==16 and sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        assert topology({k:new[k] for k in new.files},g)['passed']
        for key in new.files:
            p=new[key];e=panel['branch_assignment'][key]
            assert np.array_equal(common[f"{name}_T{e['level']:.2f}_{e['branch']}"],physical(p,g))
            if (name,key) not in repairs:
                assert np.array_equal(p,old[key]);unchanged+=1;continue
            r=repairs[name,key];f=r['fit'];k=np.array(f['source_knots']);co=np.array(f['source_controls'])
            obs=np.array(f['native_observations']);ot=np.array(f['observation_parameters']);direct=np.array(f['direct_observation_mask'],bool)
            err=np.linalg.norm(basis(ot,k)@co-obs,axis=1)
            assert err[direct].max()<1.9 and np.quantile(err[direct],.95)<1.3
            assert abs(err[direct].max()-f['direct_source_max_pixels'])<1e-8
            assert f['whole_turn_in_fit'] and f['end_slope_prescribed'] and f['user_requested_outlet_normal_condition'] and not f['horizontal_piece_attached']
            assert f['computed_field_used'] is False and f['equality_max']<1e-7
            L=f['source_length'];tt=np.linspace(1e-6,L-1e-6,16000);dt=deriv(tt,k,order=1)@co
            end=deriv(np.array([L-1e-6]),k,order=1)@co
            vx=(end[0,0]-g['outlet_shear']*end[0,1])/g['x_pixels_per_radius']
            vy=(g['flow_axis_slope']*end[0,0]-end[0,1])/g['y_pixels_per_radius']
            normal_angle=float(np.degrees(np.arctan2(abs(vy),abs(vx))))
            assert normal_angle<.001
            th=np.linspace(f['head_monotone_start_t'],L-1e-6,16000)
            dd=deriv(th,k,order=1)@co
            signed=f['head_monotone_sign']*(dd[:,1]-g['flow_axis_slope']*dd[:,0])
            assert signed.min()>-1e-5

            signs=np.sign(dt[:,0][abs(dt[:,0])>.03]);turns=int(np.sum(signs[1:]!=signs[:-1]))
            assert turns==1 and np.linalg.norm(dt,axis=1).min()>.1
            assert len(np.unique(k[(k>0)&(k<L)]))==len(k[(k>0)&(k<L)])
            q=p[::-1] if r['reverse'] else p
            frame_ends=q[[0,-1]] if r['branch']=='inner_return' else q[-1:]
            frame_errors=abs(frame_ends[:,0]-g['outlet_shear']*frame_ends[:,1]-g['outlet_intercept'])
            assert frame_errors.max()<1e-7
            if r['branch']!='inner_return':
                before=old[key][::-1] if r['reverse'] else old[key];n=f['unchanged_body_prefix_points']
                assert np.array_equal(q[:n],before[:n])
            records.append(dict(reference=name,level=r['level'],whole_source_interval_pixels=L,
                turn_location_in_source_interval=f['source_turn_t'],source_direct_position_max_pixels=float(err[direct].max()),
                source_direct_position_rms_pixels=float(np.sqrt(np.mean(err[direct]**2))),frame_endpoint_count=len(frame_ends),normal_angle_degrees=normal_angle,
                source_frame_endpoint_max_pixels=float(frame_errors.max()),x_direction_changes=turns,
                min_parametric_speed=float(np.linalg.norm(dt,axis=1).min()),single_C2_spline=True,
                reconstructed_frame_or_glyph_parts_not_independent_measurements=True))
    assert len(records)==8 and unchanged==24
    guards=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for path,expected in guards.items():assert sha(R/path)==expected,path
    source_csv=out/'reference_curves_common_coordinates.csv'
    with source_csv.open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
    for row in rows:
        r=repairs.get((row['reference'],row['component']))
        if r is None:continue
        f=r['fit'];p=np.load(R/meta['panels'][row['reference']]['native_source_file'])[row['component']]
        index=int(row['point']);qi=len(p)-1-index if r['reverse'] else index
        first=f['unchanged_body_prefix_points']
        t=(qi-first)*f['source_length']/max(1,len(p)-first-1)
        if t>=f['head_monotone_start_t']:row['support_kind']='user_condition_outlet_normal_reconstruction'
    with source_csv.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    exports={}
    for stem in ['cylinder_temperature_threeway_outlet_normal_preview','cylinder_temperature_threeway_outlet_normal_outlet',
                 'cylinder_temperature_wall_outlet_normal','cylinder_temperature_shock_outlet_normal']:
        for ext in ['png','pdf','svg']:
            path=R/'figures_new/short_completion'/f'{stem}.{ext}';assert path.stat().st_size>1000;exports[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1 and all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    report=dict(status='PASS_THREE_METHOD_OUTLET_NORMAL_RECONSTRUCTION_PREVIEW',whole_turn_checks=records,unchanged_components=unchanged,
        source_and_paper_sha256=guards,export_sha256=exports,source_csv_sha256=sha(out/'reference_curves_common_coordinates.csv'),
        source_metrics_are_digitisation_only=True,computed_values_modified=False,paper_replaced=False,
        existing_nearwall_reconstruction_retained_and_disclosed=True,user_outlet_normal_condition_not_a_measured_reference_derivative=True,three_legend_methods_only=True)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],independent_audit='checks.json',whole_outlet_visual_QA=True,
        frame_end_caps_are_source_geometry_only=True,source_frames_are_not_aligned_to_computed_result=True)
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    pointer=dict(preview_only=True,paper_replaced=False,data_directory=str(out.relative_to(R)),
        main_preview='figures_new/short_completion/cylinder_temperature_threeway_outlet_normal_preview.png',
        outlet_preview='figures_new/short_completion/cylinder_temperature_threeway_outlet_normal_outlet.png',
        source_position_overlay='figures_new/short_completion/temperature_outlet_normal_source_check.png',
        independent_audit=str((out/'checks.json').relative_to(R)),obscured_intervals_are_inferred_not_independent_validation=True)
    (R/'revision/temperature_figure_current_preview.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],unchanged_components=unchanged,whole_turn_checks=records),ensure_ascii=False))

if __name__=='__main__':main()
