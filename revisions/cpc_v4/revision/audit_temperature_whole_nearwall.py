"""Check full-interval source positions and disclose paired-source imputation."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from crossvalidate_temperature_panels import physical,topology
from review_temperature_whole_nearwall import polar,native,orient

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def same_suffix(a,b):
    n=0
    for x,y in zip(a[::-1],b[::-1]):
        if not np.array_equal(x,y):break
        n+=1
    return n

def main():
    out=R/'results/temperature_whole_nearwall'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    pos=[];paired=[];unchanged=0
    for r in meta['whole_nearwall_repairs']:
        f=r['fit']
        if r['kind']=='independent_native_position_refit':
            direct=np.array(f['direct_native_centres']);fitted=np.array(f['fitted_native_centres'])
            err=np.linalg.norm(direct-fitted,axis=1)
            assert err.max()<1.85 and abs(err.max()-f['native_source_centre_max_pixels'])<1e-8
            assert f['native_position_correction_max_pixels']<=1.5
            pos.append(dict(level=r['level'],readable_position_max_pixels=float(err.max()),
                readable_position_rms_pixels=float(np.sqrt(np.mean(err**2))),correction_max_pixels=f['native_position_correction_max_pixels']))
        else:
            assert abs(np.median(f['source_radius_offsets'])-f['source_radius_offset'])<1e-10
            direct=np.array(f['direct_lower_centres']);fit=np.array(f['fitted_lower_centres'])
            err=np.linalg.norm(direct-fit,axis=1);assert err.max()<2.2
            g=meta['panels']['Zhong']['independent_geometry_registration']
            ph,_=polar(physical(direct,g));grid=np.array(f['physical_angles']);rad=np.array(f['reconstructed_radii'])
            assert np.all(np.diff(grid)>0) and rad.min()>1.001
            assert f['computed_coordinates_used'] is False and f['obscured_continuation_independent_validation'] is False
            paired.append(dict(level=r['level'],relative_source_radius_offset=f['source_radius_offset'],
                readable_lower_position_max_pixels=float(err.max()),readable_lower_position_rms_pixels=float(np.sqrt(np.mean(err**2))),
                offset_source_samples=f['source_offset_sample_count'],inferred_interval_not_independent_validation=True))
    assert len(pos)==8 and len(paired)==4
    common=np.load(out/'reference_curves_common_coordinates.npz');preserved=[]
    for name,panel in meta['panels'].items():
        z=np.load(R/panel['native_source_file']);old=np.load(R/parent['panels'][name]['native_source_file'])
        assert len(z.files)==16 and sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        assert topology({k:z[k] for k in z.files},panel['independent_geometry_registration'])['passed']
        assert panel['independent_geometry_registration']==parent['panels'][name]['independent_geometry_registration']
        for key in z.files:
            e=panel['branch_assignment'][key];tag=f"{name}_T{e['level']:.2f}_{e['branch']}"
            assert np.array_equal(common[tag],physical(z[key],panel['independent_geometry_registration']))
            if np.array_equal(z[key],old[key]):unchanged+=1
            else:
                q,_=orient(z[key],panel['independent_geometry_registration']);before,_=orient(old[key],panel['independent_geometry_registration'])
                n=same_suffix(q,before);assert n>50,(name,key,n)
                preserved.append(dict(reference=name,level=e['level'],unchanged_body_points=n))
    assert unchanged==20 and len(preserved)==12
    guard=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for path,expected in guard.items():assert sha(R/path)==expected,path
    csv=out/'reference_curves_common_coordinates.csv';text=csv.read_text(encoding='utf8')
    assert 'obscured_paired_source_reconstruction' in text and 'obscured_own_source_continuation' in text
    exports={}
    for stem in ['cylinder_temperature_threeway_whole_nearwall_preview','cylinder_temperature_threeway_whole_nearwall_outlet',
                 'cylinder_temperature_wall_whole_nearwall','cylinder_temperature_shock_whole_nearwall']:
        for ext in ['png','pdf','svg']:
            path=R/'figures_new/short_completion'/f'{stem}.{ext}';assert path.stat().st_size>1000;exports[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1 and all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong','Pale'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    report=dict(status='PASS_SOURCE_POSITION_PREVIEW_WITH_VISIBLE_RECONSTRUCTION',upper_source_position_checks=pos,
        lower_clear_overlap_position_checks=paired,unchanged_components=unchanged,preserved_body_intervals=preserved,
        source_and_paper_sha256=guard,export_sha256=exports,source_csv_sha256=sha(csv),
        pale_segments_are_explicitly_inferred=True,paired_source_gaps_not_independent_reference_validation=True,
        computed_solution_used_for_reference_positions=False,paper_replaced=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],source_position_audit='checks.json',visual_QA_completed=True,
        pale_reconstructed_segments=True,paired_source_imputation_disclosed=True)
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    pointer=dict(preview_only=True,paper_replaced=False,data_directory=str(out.relative_to(R)),
        main_preview='figures_new/short_completion/cylinder_temperature_threeway_whole_nearwall_preview.png',
        nearwall_preview='figures_new/short_completion/cylinder_temperature_wall_whole_nearwall.png',
        source_position_overlay='figures_new/short_completion/temperature_whole_nearwall_source_positions.png',
        independent_audit=str((out/'checks.json').relative_to(R)),obscured_intervals_are_inferred_not_independent_validation=True)
    (R/'revision/temperature_figure_current_preview.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=report['status'],unchanged_components=unchanged,source_position_checks=pos,source_overlap_checks=paired),ensure_ascii=False))

if __name__=='__main__':main()
