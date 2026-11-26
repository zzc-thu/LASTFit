"""Native-image support and frozen-input checks for the contour preview."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image

out=R/'results/temperature_outlet_reaudit'
m=json.loads((out/'extraction_manifest.json').read_text(encoding='utf-8'))
g=json.loads((R/m['registration_file']).read_text(encoding='utf-8'))['registration']
im=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))<128
source=np.load(out/'reference_vector_segments.npz')
stats=[]; all_distances=[]
for key in source:
    p=source[key]; allowed=np.ones(len(p),bool)
    for x0,y0,x1,y1 in m['source_annotations_excluded']:
        allowed &= ~((p[:,0]>=x0-2)&(p[:,0]<=x1+2)&(p[:,1]>=y0-2)&(p[:,1]<=y1+2))
    distances=[]
    for x,y in p[allowed]:
        ix,iy=int(round(x)),int(round(y))
        y0,y1=max(0,iy-6),min(im.shape[0],iy+7)
        x0,x1=max(0,ix-6),min(im.shape[1],ix+7)
        black=np.argwhere(im[y0:y1,x0:x1])
        distances.append(float(np.min(np.hypot(black[:,1]+x0-x,black[:,0]+y0-y))))
    ux=(p[:,0]-g['outlet_shear']*p[:,1]-g['outlet_intercept'])/g['x_pixels_per_radius']
    uy=(g['flow_axis_pixel_y']+g['flow_axis_slope']*(p[:,0]-g['flow_axis_pixel_x_reference'])-p[:,1])/g['y_pixels_per_radius']
    stats.append(dict(segment=key,points=len(p),r_min=float(np.hypot(ux,uy).min()),
        nearest_source_ink_max_pixels=max(distances),nearest_source_ink_rms_pixels=float(np.sqrt(np.mean(np.square(distances))))))
    all_distances.extend(distances)
def sha(p):return hashlib.sha256((R/p).read_bytes()).hexdigest()
frozen_field='results/available_restart_audit/circular_cylinder_midspan.npz'
assert sha(frozen_field)=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
assert sha('output/pdf/manuscript_v4_reused_results.pdf')=='8918ea828066fc06fe6a9e61f5bda8e933ecdb989dc6e1877f360679dfade07b'
assert max(all_distances)<2.5, max(all_distances)
assert not any(c['boundary']=='source outlet centre' for c in m['boundary_junction_closures'])
record=dict(status='PASS_NATIVE_INK_AND_FROZEN_INPUT_CHECKS',source_sha256=m['source_sha256'],
    field_sha256=sha(frozen_field),manuscript_pdf_unchanged=True,computed_values_changed=False,
    production_runs_launched=False,source_only_global_registration=True,individual_curve_translations=False,
    native_ink_support_max_pixels=max(all_distances),native_ink_support_rms_pixels=float(np.sqrt(np.mean(np.square(all_distances)))),
    segments=stats,outlet_rays_withdrawn=True,reported_levels=list(np.arange(4.25,7.501,.25)),
    interpretation='Image-support check verifies digitisation fidelity, not CFD/reference agreement. Residual local differences are retained.',
    preview='figures_new/short_completion/cylinder_temperature_outlet_reaudit_preview.png')
(out/'checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in record.items() if k!='segments'},ensure_ascii=False,indent=2))
