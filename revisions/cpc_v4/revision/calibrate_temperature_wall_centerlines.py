"""Independent scan calibration from line centres, never from computed isotherms."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

source=R/'inputs/reference_comparison/zhong1998_figure16.png'
im=np.array(Image.open(source).convert('L'))
out=R/'results/temperature_centerline_audit';out.mkdir(exist_ok=True)

outlet=[]
for y in range(970,1240):
 hits=np.flatnonzero(im[y,:348]<128)
 if not len(hits):continue
 hi=int(hits[-1]);lo=hi
 while lo>320 and im[y,lo-1]<128:lo-=1
 if 3<=hi-lo+1<=7:outlet.append((y,(lo+hi)/2,hi-lo+1))
outlet=np.array(outlet);m,b=np.polyfit(outlet[:,0],outlet[:,1],1)

axis=[]
for x in range(10,93):
 ys=np.flatnonzero(im[635:647,x]<128)+635
 if 2<=len(ys)<=6 and np.all(np.diff(ys)==1):axis.append((x,float(ys.mean())))
axis=np.array(axis)

wall=[]
for x in range(170,341):
 ys=np.flatnonzero(im[645:900,x]<128)+645
 if not len(ys):continue
 lo=int(ys[0]);hi=lo
 while hi+1<900 and im[hi+1,x]<128:hi+=1
 normal_y=((lo+hi)/2-640)/230
 transverse_width=(hi-lo+1)*normal_y
 if 3.5<=transverse_width<=6.5:
  wall.append((x,(lo+hi)/2,(hi-lo)*normal_y/2))
wall=np.array(wall)
half_stroke=float(np.median(wall[:,2]))
edge_y=np.arange(650,856)
edge_x=np.array([np.flatnonzero(im[y,:375]<128)[-1] for y in edge_y],float)
inner=np.c_[edge_x,edge_y]

def signed_pixel_distance(points,parameters):
 rx,ry,slope,axis50=parameters
 x,y=points.T
 u=(x-m*y-b)/rx;v=(slope*(x-50)+axis50-y)/ry
 rad=np.hypot(u,v)
 gx=(u/rx+v*slope/ry)/rad
 gy=(-u*m/rx-v/ry)/rad
 return (rad-1)/np.hypot(gx,gy)

def residual(parameters):
 # Geometry features only. Printed-axis wiggles are weighted at their raster
 # scale; no point from the temperature comparison enters this objective.
 rx,ry,slope,axis50=parameters
 return np.r_[signed_pixel_distance(wall[:,:2],parameters),
              signed_pixel_distance(inner,parameters)+half_stroke,
              (slope*(axis[:,0]-50)+axis50-axis[:,1])/.5]

parameters=np.array([230.,230.,0.,640.])
for iteration in range(35):
 res=residual(parameters)
 steps=np.array([.001,.001,.000001,.001]);jac=[]
 for i,h in enumerate(steps):
  pert=parameters.copy();pert[i]+=h;jac.append((residual(pert)-res)/h)
 jac=np.array(jac).T
 delta=np.linalg.lstsq(jac,-res,rcond=None)[0]
 for alpha in [1.,.5,.25,.125,.0625]:
  trial=parameters+alpha*delta
  if np.mean(residual(trial)**2)<np.mean(res**2):parameters=trial;break
 else:break
 if np.linalg.norm(delta)<1e-8:break

rx,ry,slope,axis50=parameters
registration=dict(flow_axis_pixel_y=float(axis50),flow_axis_pixel_x_reference=50.,
 flow_axis_slope=float(slope),outlet_shear=float(m),outlet_intercept=float(b),
 x_pixels_per_radius=float(rx),y_pixels_per_radius=float(ry),
 policy='One source-only affine calibration from wall/outlet stroke centrelines and stagnation axis; no individual temperature contour alignment.',
 transform='X=1+(px-outlet_shear*py-outlet_intercept)/rx;Y=(axis50+axis_slope*(px-50)-py)/ry')
wallerr=signed_pixel_distance(wall[:,:2],parameters)
edgeerr=signed_pixel_distance(inner,parameters)+half_stroke
axiserr=slope*(axis[:,0]-50)+axis50-axis[:,1]
record=dict(status='AWAITING_SOURCE_GEOMETRY_VISUAL_QA',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
 registration=registration,
 measured_half_wall_stroke_pixels=half_stroke,
 source_features=dict(wall_centres=len(wall),inner_wall_edge=len(inner),axis_centres=len(axis),outlet_centres=len(outlet)),
 residual_rms_source_pixels=dict(wall_centres=float(np.sqrt(np.mean(wallerr**2))),
 inner_edge_offset_model=float(np.sqrt(np.mean(edgeerr**2))),axis=float(np.sqrt(np.mean(axiserr**2))),
 outlet=float(np.sqrt(np.mean((outlet[:,1]-np.polyval([m,b],outlet[:,0]))**2)))),
 wall_centres_max_abs_residual_source_pixels=float(max(abs(wallerr))),
 source_arrays=dict(wall_centres=wall.tolist(),axis_centres=axis.tolist(),outlet_centres=outlet.tolist()),
 computed_field_used=False,temperature_contour_used=False,production_runs_launched=False)
(out/'registration_candidate.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')

# Invert the source-only affine map for a unit circular wall.
phi=np.linspace(0,np.pi/2,500)
physical=np.c_[-np.cos(phi),-np.sin(phi)]
matrix=np.array([[1,-m],[slope,-1]])
right=np.c_[rx*physical[:,0]+b,ry*physical[:,1]-axis50+50*slope]
pixels=np.linalg.solve(matrix,right.T).T
fig,ax=plt.subplots(figsize=(6,6));ax.imshow(im,cmap='gray',interpolation='nearest')
ax.plot(pixels[:,0],pixels[:,1],color='#df3329',lw=.9,label='Fitted wall centreline')
ax.scatter(wall[:,0],wall[:,1],s=3,c='#159947',label='Unmerged wall-stroke centres')
ax.set_xlim(80,355);ax.set_ylim(900,620);ax.set_aspect('equal');ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(out/'source_wall_centerline_check.png',dpi=200);plt.close(fig)
print(json.dumps({k:v for k,v in record.items() if k!='source_arrays'},ensure_ascii=False,indent=2))
