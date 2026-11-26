"""Audit readable-source accuracy and direction of explicitly reconstructed gaps."""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv
from crossvalidate_temperature_panels import physical,topology

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    out=R/'results/temperature_nearwall_direction'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    guards=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for p,expected in guards.items():assert sha(R/p)==expected,p
    field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    fig,ax=plt.subplots();levels=[6.,6.25,6.5,6.75]
    cs=ax.contour(field['X'],field['Y'],field['T'],levels=levels)
    cparts=dict(zip(cs.levels,cs.allsegs));plt.close(fig)
    repairs={(r['reference'],r['component']):r for r in meta['directional_nearwall_repairs']}
    common=np.load(out/'reference_curves_common_coordinates.npz');checks=[];unchanged=0;csvrows=[]
    for name,panel in meta['panels'].items():
        z=np.load(R/panel['native_source_file']);old=np.load(R/parent['panels'][name]['native_source_file'])
        assert sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        assert topology({k:z[k] for k in z.files},panel['independent_geometry_registration'])['passed']
        g=panel['independent_geometry_registration'];assert g==parent['panels'][name]['independent_geometry_registration']
        for key in z.files:
            e=panel['branch_assignment'][key];p=z[key];xy=physical(p,g)
            tag=f"{name}_T{e['level']:.2f}_{e['branch']}";assert np.array_equal(common[tag],xy)
            r=repairs.get((name,key))
            if r is None:assert np.array_equal(p,old[key]);unchanged+=1
            else:
                f=r['fit'];q=p[::-1] if r['reverse'] else p
                k=np.array(f['source_knots']);co=np.array(f['x_controls']);L=k[-1]
                t=np.linspace(0,L,16000);curve=np.c_[basis(t,k)@co,t+f['source_y_start']]
                direct=[o for o in f['observations'] if o['kind']=='isolated_native_centre']
                distance=[float(np.min(np.linalg.norm(curve-[o['x'],o['y']],axis=1))) for o in direct]
                assert max(distance)<1.85 and f['join_constraint_max']<1e-7
                start_slope=float((deriv(np.array([1e-6]),k,order=1)@co).item())
                guide=f['entry_source_direction_guide'];assert .85*guide-1e-5<=start_slope<=1.15*guide+1e-5
                td=np.linspace(1e-6,max(1e-5,f['old_native_end'][1]-f['source_y_start']),12000)
                min_slope=float(np.min(deriv(td,k,order=1)@co));assert min_slope>=.65*guide-1e-5
                assert q[0,1]<=f['old_native_end'][1]
                assert f['source_coordinates_copied'] is False and f['computed_coordinates_used'] is False
                qxy=physical(q,g);arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(qxy,axis=0),axis=1))]
                qi=int(np.searchsorted(arc,.03));v=qxy[qi]-qxy[0]
                refcurve=min([a for a in cparts[r['level']] if len(a)>3],key=lambda a:np.min(np.linalg.norm(a-qxy[0],axis=1)))
                cj=int(np.argmin(np.linalg.norm(refcurve-qxy[0],axis=1)))
                cv=refcurve[min(len(refcurve)-1,cj+3)]-refcurve[max(0,cj-3)]
                angle=float(np.degrees(np.arccos(np.clip(abs(np.dot(v,cv)/np.linalg.norm(v)/np.linalg.norm(cv)),0,1))))
                checks.append(dict(level=r['level'],source_centre_distance_max_pixels=max(distance),source_entry_slope_guide=guide,
                    fitted_entry_slope=start_slope,min_obscured_interval_slope=min_slope,
                    direction_angle_to_present_degrees=angle,independent_positional_validation_of_obscured_interval=False))
            inherited=next((a for a in meta['nearwall_completion_repairs'] if a['reference']==name and a['component']==key),None)
            for j,(a,b) in enumerate(zip(p,xy)):
                support='parent_source_trace'
                f=r['fit'] if r else inherited['fit'] if inherited else None
                if f is not None and a[1]<=f['source_join'][1]:
                    support='source_guided_fit'
                    if a[1]<f['old_native_end'][1] or any(x0-1<=a[0]<=x1+1 and y0-1<=a[1]<=y1+1 for x0,y0,x1,y1 in f['glyph_intervals']):
                        support='obscured_source_direction_reconstruction' if r else 'parent_obscured_reconstruction'
                csvrows.append([name,key,e['level'],e['branch'],j,*a,*b,support])
    assert len(checks)==4 and unchanged==28
    with (out/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind']);w.writerows(csvrows)
    exports={}
    for stem in ['cylinder_temperature_threeway_direction_corrected_preview','cylinder_temperature_threeway_direction_corrected_outlet',
                 'cylinder_temperature_wall_direction_corrected','cylinder_temperature_shock_direction_corrected']:
        for ext in ['png','pdf','svg']:
            path=R/'figures_new/short_completion'/f'{stem}.{ext}';assert path.stat().st_size>1000;exports[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1 and all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    report=dict(status='PASS_DIRECTION_PREVIEW_WITH_MARKED_RECONSTRUCTION',checks=checks,
        unaffected_components_bit_identical=unchanged,source_and_paper_sha256=guards,export_sha256=exports,
        readable_segments_remain_source_based=True,obscured_intervals_not_independent_reference_measurements=True,
        computed_values_not_used_for_reference_fit=True,paper_replaced=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],visual_QA_completed=True,independent_audit='checks.json',obscured_reconstruction_disclosed=True)
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    for filename in ['checks.json','preview_manifest.json']:
        path=R/'results/temperature_nearwall_complete'/filename
        old=json.loads(path.read_text(encoding='utf8'));old['superseded_technical_status']=old['status'];old.update(status='WITHDRAWN_VERTICAL_FAN_IN_VISUAL_FAILURE',
            reason='Long obscured-interval extrapolation had an unsupported vertical fan-in; not a paper-ready reconstruction.',superseded_by=str(out.relative_to(R)))
        path.write_text(json.dumps(old,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],checks=checks),ensure_ascii=False))

if __name__=='__main__':main()
