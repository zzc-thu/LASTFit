"""Reconstruct each raster pressure line independently, within source resolution."""
from pathlib import Path
import sys,json,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image,ImageDraw
root=R/'inputs/reference_reextraction'
d=np.load(root/'li2008_primary_curves.npz')
m=json.loads((root/'li2008_reextraction_manifest.json').read_text(encoding='utf-8'))

def basis(t,knots):
 b=((t[:,None]>=knots[:-1])&(t[:,None]<knots[1:])).astype(float)
 for k in range(1,4):
  z=np.zeros((len(t),len(knots)-k-1))
  for j in range(z.shape[1]):
   a,c=knots[j+k]-knots[j],knots[j+k+1]-knots[j+1]
   if a>0:z[:,j]+=(t-knots[j])/a*b[:,j]
   if c>0:z[:,j]+=(knots[j+k+1]-t)/c*b[:,j+1]
  b=z
 b[t==knots[-1],-1]=1
 return b

out={}; report={};visual=Image.open(root/'li2008_figure3.png').convert('RGB');draw=ImageDraw.Draw(visual)
for name in ['leeward','windward']:
 x=d[name+'_source_x'].astype(float);y=d[name+'_source_y'];s=d[name+'_s']
 variants=[];records=[]
 for spacing in [120,180,240]:
  # Denser fixed source-coordinate knots at the spherical/conical transition.
  transition=m['axis_calibration'][name]['x_origin']+1.6*m['axis_calibration'][name]['pixels_per_s']
  interior=np.unique(np.r_[np.arange(x[0]+40,transition,40),np.arange(transition+spacing,x[-1]-spacing/2,spacing),
                m['axis_calibration'][name]['x_origin']+np.array([1.40,1.46,1.49,1.52,1.58])*m['axis_calibration'][name]['pixels_per_s']])
  knots=np.r_[np.repeat(x[0],4),interior,np.repeat(x[-1],4)]
  b=basis(x,knots);reg=np.diff(np.eye(b.shape[1]),n=2,axis=0);weights=np.ones(len(x))
  for _ in range(8):
   co=np.linalg.lstsq(np.vstack([b*weights[:,None],.035*reg]),np.r_[y*weights,np.zeros(len(reg))],rcond=None)[0]
   fitted=b@co;err=fitted-y;weights=np.minimum(1,1/np.maximum(abs(err),1e-8))
  variants.append(fitted)
  records.append(dict(knot_spacing_source_pixels=spacing,rms_source_pixels=float(np.sqrt(np.mean(err**2))),
       max_abs_source_pixels=float(max(abs(err))),fraction_within_one_source_pixel=float(np.mean(abs(err)<=1)),
       monotonic_violations=int(np.sum(np.diff(fitted)<-1e-8))))
 pscale=m['axis_calibration'][name]['pressure_per_pixel'];intercept=m['axis_calibration'][name]['pressure_intercept']
 pressure=pscale*variants[1]+intercept
 out[name+'_s']=s;out[name+'_pressure']=pressure
 out[name+'_pressure_lowcomplexity']=pscale*variants[2]+intercept
 out[name+'_pressure_highcomplexity']=pscale*variants[0]+intercept
 report[name]=records
 for xx,yy in zip(x,variants[1]):draw.point((int(xx),int(round(yy))),fill=(230,0,0))
 with (root/f'Li2008_fig3_{name}_resolution_fit.csv').open('w',newline='',encoding='utf-8') as f:
  w=csv.writer(f);w.writerow(['s_over_rn','p_over_pinf','source_x','source_y_fitted','source_y_traced']);w.writerows(zip(s,pressure,x,variants[1],y))
np.savez_compressed(root/'li2008_resolution_curves.npz',**out)
visual.save(root/'li2008_resolution_fit_overlay.png')
record=dict(status='AWAITING_NATIVE_IMAGE_VISUAL_REVIEW',algorithm='Independent robust cubic B-spline fits to each original solid-line pixel trace; fixed source-coordinate knot spacing, not fitted to present CFD or to the pressure difference.',
 selected_tail_knot_spacing_source_pixels=180,head_knot_spacing_source_pixels=40,source_fit_checks=report,
 resolution_allowance='One vertical source pixel per pressure line. The difference uses the conservative sum of the two pixel allowances; not experimental uncertainty.',
 includes_present_solution_prior=False)
(root/'li2008_resolution_fit_manifest.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
print(json.dumps(record,indent=2))
