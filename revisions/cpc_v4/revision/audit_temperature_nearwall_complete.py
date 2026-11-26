"""Independent audit of no-shortening source completion and trend-only CFD QA."""
from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fitz
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv
from crossvalidate_temperature_panels import physical,topology

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    out=R/'results/temperature_nearwall_complete'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    fieldfile=R/'results/available_restart_audit/circular_cylinder_midspan.npz'
    field=np.load(fieldfile);fig,ax=plt.subplots()
    levels=np.arange(5.5,7.251,.25)
    contours=ax.contour(field['X'],field['Y'],field['T'],levels=levels)
    segments={float(level):parts for level,parts in zip(contours.levels,contours.allsegs)};plt.close(fig)
    audits=[];unchanged=0;repairs={(r['reference'],r['component']):r for r in meta['nearwall_completion_repairs']}
    for name,panel in meta['panels'].items():
        native=np.load(R/panel['native_source_file']);old=np.load(R/parent['panels'][name]['native_source_file'])
        assert sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        assert len(native.files)==16 and topology({k:native[k] for k in native.files},panel['independent_geometry_registration'])['passed']
        g=panel['independent_geometry_registration'];assert g==parent['panels'][name]['independent_geometry_registration']
        for key in native.files:
            if (name,key) not in repairs:
                assert np.array_equal(native[key],old[key]);unchanged+=1;continue
            r=repairs[name,key];f=r['fit'];p=native[key][::-1] if r['reverse'] else native[key]
            q=old[key][::-1] if r['reverse'] else old[key]
            assert p[0,1]<=q[0,1]+1e-8 and f['source_y_extension_pixels']>=0
            j=f['source_join_index'];join=int(np.argmin(np.linalg.norm(p-q[j],axis=1)))
            assert np.array_equal(p[join:],q[j:]),(name,key,'body coordinates changed')
            k=np.array(f['source_knots']);co=np.array(f['x_controls']);L=k[-1]
            tt=np.linspace(0,L,12000);curve=np.c_[basis(tt,k)@co,tt+f['source_y_start']]
            measured=[o for o in f['observations'] if o['kind']=='isolated_native_centre']
            distance=[]
            for o in measured:distance.append(float(np.min(np.linalg.norm(curve-np.array([o['x'],o['y']]),axis=1))))
            assert max(distance)<1.85 and f['join_constraint_max']<1e-7
            if f['neighbour_min_spacing_pixels'] is not None:assert f['neighbour_min_spacing_pixels']>.7999
            xy=physical(curve,g);assert np.hypot(xy[:,0]-1,xy[:,1]).min()>1.0009
            # The numerical solution helps assess the broad physical trend,
            # never the reference coordinates. Average over a visible body
            # interval rather than comparing one raster pixel or grid edge.
            target=physical(q[min(j,len(q)-1):min(j+1,len(q))],g)[0]
            parts=[part for part in segments[r['level']] if len(part)>3]
            part=min(parts,key=lambda a:np.min(np.linalg.norm(a-target,axis=1)))
            ci=int(np.argmin(np.linalg.norm(part-target,axis=1)))
            cdir=part[min(len(part)-1,ci+3)]-part[max(0,ci-3)]
            refpoint=xy[-1];arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
            ri=int(np.searchsorted(arc,max(0,arc[-1]-.025)))
            rdir=refpoint-xy[ri]
            cosine=float(abs(np.dot(cdir,rdir)/(np.linalg.norm(cdir)*np.linalg.norm(rdir))))
            angle=float(np.degrees(np.arccos(np.clip(cosine,-1,1))))
            if name=='Zhong' and r['level']==5.75:assert f['min_dx_dy']>=.25
            audits.append(dict(reference=name,level=r['level'],extension_in_source_y_pixels=f['source_y_extension_pixels'],
                direct_source_nearest_distance_max_pixels=max(distance),
                glyph_reconstruction_seed_rows=len(f['annotation_continuation_seed']),
                preserved_body_points=len(q)-j,broad_direction_angle_to_present_degrees=angle,
                present_solution_used_for_position_fit=False))
    assert len(audits)==16 and unchanged==16
    guards=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for path,expected in guards.items():assert sha(R/path)==expected,path
    common=np.load(out/'reference_curves_common_coordinates.npz')
    csv_rows=[]
    for name,panel in meta['panels'].items():
        native=np.load(R/panel['native_source_file'])
        for key in native.files:
            e=panel['branch_assignment'][key];tag=f"{name}_T{e['level']:.2f}_{e['branch']}"
            assert np.array_equal(common[tag],physical(native[key],panel['independent_geometry_registration']))
            p=native[key];xy=physical(p,panel['independent_geometry_registration'])
            repair=repairs.get((name,key));f=repair['fit'] if repair else None
            for j,(point,physical_point) in enumerate(zip(p,xy)):
                support='unchanged_parent_trace'
                if f is not None and point[1]<=f['source_join'][1]+1e-7:
                    support='source_guided_nearwall_fit'
                    if any(x0-1<=point[0]<=x1+1 and y0-1<=point[1]<=y1+1 for x0,y0,x1,y1 in f['glyph_intervals']):support='glyph_trend_reconstruction'
                    elif any(o['kind']=='visible_outer_edge_estimate' and abs(o['y']-point[1])<.6 for o in f['observations']):support='visible_edge_guided_fit'
                csv_rows.append([name,key,e['level'],e['branch'],j,*point,*physical_point,support])
    with (out/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind']);w.writerows(csv_rows)
    exports={}
    for stem in ['cylinder_temperature_threeway_nearwall_complete_preview','cylinder_temperature_threeway_nearwall_complete_outlet',
                 'cylinder_temperature_wall_nearwall_complete','cylinder_temperature_shock_nearwall_complete']:
        for ext in ['png','pdf','svg']:
            p=R/'figures_new/short_completion'/f'{stem}.{ext}';assert p.stat().st_size>1000
            exports[str(p.relative_to(R))]=sha(p)
            if ext=='pdf':
                with fitz.open(p) as doc:
                    assert len(doc)==1 and all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in p.read_text(encoding='utf8')
    report=dict(status='PASS_NEARWALL_NO_SHORTENING_SOURCE_REVIEW',audits=audits,
        unaffected_components_bit_identical=unchanged,numerical_field_sha256=sha(fieldfile),
        source_and_paper_sha256=guards,export_sha256=exports,
        present_solution_used_for_direction_QA_only=True,source_position_errors_are_digitisation_only=True,
        source_csv_sha256=sha(out/'reference_curves_common_coordinates.csv'),
        glyph_continuations_are_reconstructions_not_independent_measurements=True,
        paper_replaced=False,production_runs_launched=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],source_visual_QA=True,present_direction_QA=True,independent_audit='checks.json')
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],extended=sum(a['extension_in_source_y_pixels']>.01 for a in audits),
        direction_checks=[(a['reference'],a['level'],round(a['broad_direction_angle_to_present_degrees'],2)) for a in audits]),ensure_ascii=False))

if __name__=='__main__':main()
