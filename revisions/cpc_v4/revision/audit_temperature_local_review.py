"""Audit source-supported end corrections without recomputing CFD."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from crossvalidate_temperature_panels import physical,topology

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    out=R/'results/temperature_local_review'
    meta=json.loads((out/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    retained=0;untouched=0;extensions=[];trimmed=[]
    for r in meta['local_wall_and_shock_repairs']:
        assert not r['CFD_used']
        if r['kind']=='source_shock_junction_completion':
            assert r['length_pixels']<19 and r['source_ink_distance_max_pixels']<2.1
            extensions.append(r)
        else:
            assert r['following_stroke_width_max_pixels']<=4.25
            trimmed.append(r)
    for name,panel in meta['panels'].items():
        new=np.load(R/panel['native_source_file']);old=np.load(R/parent['panels'][name]['native_source_file'])
        assert len(new.files)==16 and set(new.files)==set(old.files)
        assert sha(R/panel['native_source_file'])==panel['source_vectors_sha256']
        check=topology({k:new[k] for k in new.files},panel['independent_geometry_registration'])
        assert check['passed']
        for key in new.files:
            a=old[key];b=new[key]
            rs=[r for r in trimmed if r['reference']==name and r['component']==key]
            if rs:
                r=rs[0];n=r['removed_points']
                if np.linalg.norm(a[n]-np.array(r['retained_native_start']))<1e-8:a=a[n:]
                else:
                    assert np.linalg.norm(a[-n-1]-np.array(r['retained_native_start']))<1e-8
                    a=a[:-n]
            index=int(np.argmin(np.linalg.norm(b-a[0],axis=1)))
            assert np.array_equal(b[index:index+len(a)],a),(name,key)
            retained+=len(a)
            if np.array_equal(old[key],b):untouched+=1
    common=np.load(out/'reference_curves_common_coordinates.npz')
    for name,panel in meta['panels'].items():
        native=np.load(R/panel['native_source_file'])
        for key in native.files:
            e=panel['branch_assignment'][key];tag=f"{name}_T{e['level']:.2f}_{e['branch']}"
            assert np.array_equal(common[tag],physical(native[key],panel['independent_geometry_registration']))
    previous=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))
    for p,expected in previous['source_and_paper_sha256'].items():assert sha(R/p)==expected,p
    exports={}
    for stem in ['cylinder_temperature_threeway_local_corrected_preview','cylinder_temperature_threeway_local_corrected_outlet',
                 'cylinder_temperature_wall_local_corrected','cylinder_temperature_shock_local_corrected']:
        for ext in ['png','pdf','svg']:
            p=R/'figures_new/short_completion'/f'{stem}.{ext}'
            assert p.stat().st_size>1000;exports[str(p.relative_to(R))]=sha(p)
            if ext=='pdf':
                with fitz.open(p) as doc:
                    assert len(doc)==1
                    assert all(t in doc[0].get_text() for t in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in p.read_text(encoding='utf8')
    report=dict(status='PASS_LOCAL_SOURCE_END_REVIEW',components=32,trimmed_wall_ends=len(trimmed),
        completed_shock_junctions=len(extensions),completely_unchanged_components=untouched,
        retained_original_points_bit_identical=retained,
        max_extension_source_ink_distance_pixels=max(r['source_ink_distance_max_pixels'] for r in extensions),
        common_coordinate_export_verified=True,reference_registration_unchanged=True,
        source_and_paper_sha256=previous['source_and_paper_sha256'],export_sha256=exports,
        source_digitation_check_only=True,CFD_values_modified=False,paper_replaced=False)
    (out/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((out/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],native_pixel_visual_QA=True,independent_audit='checks.json')
    (out/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:report[k] for k in ['status','trimmed_wall_ends','completed_shock_junctions','max_extension_source_ink_distance_pixels']},ensure_ascii=False))

if __name__=='__main__':main()
