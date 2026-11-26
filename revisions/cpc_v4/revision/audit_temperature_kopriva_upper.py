"""Preview QA: attribution, source support, shared ranges and frozen inputs."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
import fitz

out=R/'results/temperature_kopriva_upper'
meta=json.loads((out/'extraction_manifest.json').read_text(encoding='utf8'))
reg=json.loads((out/'registration.json').read_text(encoding='utf8'))
image=np.array(Image.open(out/'upper_source_reflected.png').convert('L'))<128
segments=np.load(out/'reference_vector_segments.npz')
boxes=[np.array(q,float) for q in meta['source_annotations_excluded']]
for bridge in meta['annotation_bridges']:
    p=np.array(bridge['endpoints']);boxes.append(np.r_[p.min(0)-2,p.max(0)+2])
for extension in meta['boundary_continuations']:
    p=np.array([extension['start'],extension['end']]);boxes.append(np.r_[p.min(0)-2,p.max(0)+2])
errors=[];counts=[]
for key in segments.files:
    p=segments[key];keep=np.ones(len(p),bool)
    for x0,y0,x1,y1 in boxes:
        keep &= ~((p[:,0]>=x0-2)&(p[:,0]<=x1+2)&(p[:,1]>=y0-2)&(p[:,1]<=y1+2))
    d=[]
    for x,y in p[keep]:
        ix,iy=int(round(x)),int(round(y));x0=max(0,ix-7);y0=max(0,iy-7)
        points=np.argwhere(image[y0:iy+8,x0:ix+8])
        d.append(float(np.min(np.hypot(points[:,1]+x0-x,points[:,0]+y0-y))))
    errors.extend(d);counts.append(dict(segment=key,checked_points=len(d),max_native_ink_distance_pixels=max(d) if d else None))
def sha(p):return hashlib.sha256((R/p).read_bytes()).hexdigest()
assert sha('results/available_restart_audit/circular_cylinder_midspan.npz')=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
assert sha('output/pdf/manuscript_v4_reused_results.pdf')=='8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'
assert reg['metrics']['wall_centres_rms_pixels']<.6
assert meta['attribution_verified_in_caption'] and meta['source_panel']=='upper'
assert np.allclose(meta['levels'],np.arange(4.25,7.501,.25))
pdf=R/'figures_new/short_completion/cylinder_temperature_kopriva_upper_preview.pdf'
doc=fitz.open(pdf);text=doc[0].get_text()
assert 'Kopriva' in text and 'spectral' in text and 'Zhong' not in text
assert len(doc)==1
record=dict(status='AWAITING_FINAL_VISUAL_QA',source_panel='upper',reference_author='D. A. Kopriva',
    original_reference_in_Zhong='Reference50: Spectral solution of the viscous blunt body problem, AIAA Journal31(7),1235 (1993).',
    reproduced_image_source='Zhong (1998), Figure16, upper spectral panel; printed page694.',
    reference_is_not_Zhong_fifth_order_result=True,
    native_ink_distance_max_pixels=max(errors),native_ink_distance_rms_pixels=float(np.sqrt(np.mean(np.square(errors)))),
    native_ink_support_excludes_declared_interpolation_regions=True,
    geometry_metrics=reg['metrics'],per_segment=counts,
    interpolation_regions_are_source_only=True,individual_curve_alignment=False,
    source_geometry_independent_of_CFD=True,source_field_unchanged=True,paper_pdf_unchanged=True,
    source_data_sha256=sha('results/temperature_kopriva_upper/reference_vector_segments.npz'),
    preview_pdf_sha256=sha(str(pdf.relative_to(R))),production_runs_launched=False,
    scope='Qualitative contour comparison; interpolated source segments do not provide a temperature-field norm or experimental uncertainty.')
(out/'checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in record.items() if k!='per_segment'},ensure_ascii=False,indent=2))
