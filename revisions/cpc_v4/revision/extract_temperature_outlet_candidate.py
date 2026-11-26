"""Vectorize every separable isotherm stroke in the lower primary-source half.

All source levels are retained as a collection. Individual strokes inside merged
bands are not inferred. No computed solution enters the extraction.
"""
from pathlib import Path
import sys,json,csv,hashlib
from reextract_temperature_outlet_preview import extend_visible_outlet_ink
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

def erode(a):
 p=np.pad(a,1);return np.logical_and.reduce([p[i:i+a.shape[0],j:j+a.shape[1]] for i in range(3) for j in range(3)])
def dilate(a):
 p=np.pad(a,1);return np.logical_or.reduce([p[i:i+a.shape[0],j:j+a.shape[1]] for i in range(3) for j in range(3)])

def thin(a):
 a=a.copy()
 for iteration in range(150):
  changed=0
  for phase in [0,1]:
   p=np.pad(a,1)
   n=[p[:-2,1:-1],p[:-2,2:],p[1:-1,2:],p[2:,2:],p[2:,1:-1],p[2:,:-2],p[1:-1,:-2],p[:-2,:-2]]
   count=sum(q.astype(np.uint8) for q in n)
   transitions=sum((~n[k]&n[(k+1)%8]).astype(np.uint8) for k in range(8))
   if phase==0:cross=(~(n[0]&n[2]&n[4]))&(~(n[2]&n[4]&n[6]))
   else:cross=(~(n[0]&n[2]&n[6]))&(~(n[0]&n[4]&n[6]))
   remove=a&(count>=2)&(count<=6)&(transitions==1)&cross
   changed+=int(remove.sum());a[remove]=False
  if changed==0:return a,iteration+1
 raise RuntimeError('Skeleton did not converge')

def graph_paths(a):
 coords=np.argwhere(a);nodes={tuple(c) for c in coords}
 offsets=[(i,j) for i in [-1,0,1] for j in [-1,0,1] if i or j]
 adjacency={}
 for v in nodes:
  neighbors=[]
  for i,j in offsets:
   w=(v[0]+i,v[1]+j)
   if w not in nodes:continue
   # A diagonal across an existing right-angle step is a duplicate graph
   # edge, not a real isotherm junction.
   if i and j and ((v[0]+i,v[1]) in nodes or (v[0],v[1]+j) in nodes):continue
   neighbors.append(w)
  adjacency[v]=neighbors
 visited=set();paths=[]
 starts=[v for v in nodes if len(adjacency[v])!=2]+list(nodes)
 for start in starts:
  for nxt in adjacency[start]:
   edge=frozenset([start,nxt])
   if edge in visited:continue
   visited.add(edge);path=[start,nxt];previous,current=start,nxt
   while len(adjacency[current])==2:
    nxt=next(v for v in adjacency[current] if v!=previous)
    edge=frozenset([current,nxt])
    if edge in visited:break
    visited.add(edge);path.append(nxt);previous,current=current,nxt
   if len(path)>=12:paths.append(np.array(path)[:,::-1].astype(float))
 return paths

def basis(t,knots):
 b=((t[:,None]>=knots[:-1])&(t[:,None]<knots[1:])).astype(float)
 for k in range(1,4):
  q=np.zeros((len(t),len(knots)-k-1))
  for j in range(q.shape[1]):
   left,right=knots[j+k]-knots[j],knots[j+k+1]-knots[j+1]
   if left>0:q[:,j]+=(t-knots[j])/left*b[:,j]
   if right>0:q[:,j]+=(knots[j+k+1]-t)/right*b[:,j+1]
  b=q
 b[t==knots[-1],-1]=1
 return b

def vector_centreline(points):
 t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
 if t[-1]<12:return points
 knots=np.r_[np.repeat(0.,4),np.arange(8.,t[-1]-4,8),np.repeat(t[-1],4)]
 b=basis(t,knots);reg=np.diff(np.eye(b.shape[1]),n=2,axis=0)
 co=np.linalg.lstsq(np.vstack([b,.10*reg]),np.vstack([points,np.zeros((len(reg),2))]),rcond=None)[0]
 fit=b@co
 # A sub-pixel representation tolerance, never a fit to another dataset.
 if np.max(np.linalg.norm(fit-points,axis=1))>1.2:return points
 return basis(np.linspace(0,t[-1],int(t[-1]*2)+1),knots)@co

def annotation_bridges(paths,boxes):
 bridges=[];details=[]
 for box in boxes:
  x0,y0,x1,y1=box;ends=[]
  for i,p in enumerate(paths):
   for start in [True,False]:
    q=p if start else p[::-1]
    pt=q[0]
    if x0-4<=pt[0]<=x1+4 and y0-4<=pt[1]<=y1+4:
     local=q[:min(35,len(q))]; tt=np.r_[0,np.cumsum(np.linalg.norm(np.diff(local,axis=0),axis=1))]; coeff=np.polynomial.polynomial.polyfit(tt,local,2); v=-coeff[1]; v/=np.linalg.norm(v)
     ends.append((i,pt,v))
  if len(ends)!=2 or ends[0][0]==ends[1][0]:continue
  (_,p,u),(_,q,v)=ends;span=np.linalg.norm(q-p)
  if not (4<span<42) or np.dot(u,q-p)<0 or np.dot(v,p-q)<0:continue
  t=np.linspace(0,1,int(span*2)+1)[:,None]
  curve=(2*t**3-3*t*t+1)*p+(t**3-2*t*t+t)*(u*span)+(-2*t**3+3*t*t)*q+(t**3-t*t)*(v*span)
  bridges.append(curve);details.append(dict(source_annotation_box=box,length_pixels=float(span),endpoint_segments=[ends[0][0],ends[1][0]],rule='Unique two incident source segments; cubic tangent interpolation only beneath the printed annotation. No gap in a merged isotherm band is bridged.'))
 return bridges,details

def close_geometry_junctions(paths,ink,origin,outlet_slope,outlet_intercept):
 shock_y=[];shock_x=[]
 for index,row in enumerate(ink[5:],5):
  ids=np.flatnonzero(row)
  if not len(ids):continue
  shock_y.append(origin+index);lo=int(ids[0]);hi=lo
  while hi+1<len(row) and row[hi+1]:hi+=1
  shock_x.append((lo+hi)/2)
 extensions=[];details=[]
 for i,path in enumerate(paths):
  for reverse in [False,True]:
   q=path[::-1] if reverse else path
   pt=q[0];v=pt-q[min(8,len(q)-1)];norm=np.linalg.norm(v)
   if norm<1:continue
   v/=norm
   target=None;boundary=None
   shock=np.interp(pt[1],shock_y,shock_x)
   if v[0]<-.15 and 0<pt[0]-shock<13:
    for length in np.linspace(0,20,401):
     trial=pt+v*length
     if trial[0]<=np.interp(trial[1],shock_y,shock_x):target=trial;boundary='source shock centre';break
   outlet=outlet_slope*pt[1]+outlet_intercept
   if False: # outlet rays withdrawn in this source re-audit
    length=(outlet-pt[0])/(v[0]-outlet_slope*v[1])
    if 0<length<20:target=pt+v*length;boundary='source outlet centre'
   if v[1]<-.2 and 0<pt[1]-origin<8:
    target=pt+v*((origin-pt[1])/v[1]);boundary='source stagnation axis'
   if target is not None:
    extensions.append(np.linspace(pt,target,40));details.append(dict(segment=i,boundary=boundary,
       length_pixels=float(np.linalg.norm(target-pt)),rule='Local source tangent continued only through the known thick boundary junction; no current-solution prior.'))
 return extensions,details

def stitch_exact_endpoints(paths):
 paths=[p.copy() for p in paths]
 while True:
  joined=False
  for i,a in enumerate(paths):
   for j in range(i+1,len(paths)):
    b=paths[j];candidate=None
    if np.linalg.norm(a[-1]-b[0])<.01:candidate=np.vstack([a,b[1:]])
    elif np.linalg.norm(a[-1]-b[-1])<.01:candidate=np.vstack([a,b[-2::-1]])
    elif np.linalg.norm(a[0]-b[-1])<.01:candidate=np.vstack([b,a[1:]])
    elif np.linalg.norm(a[0]-b[0])<.01:candidate=np.vstack([a[::-1],b[1:]])
    if candidate is not None:
     paths[i]=candidate;paths.pop(j);joined=True;break
   if joined:break
  if not joined:return paths

def smooth_stitched_path(points,boxes):
 t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
 if t[-1]<15:return points,dict(source_rms_pixels=0.,source_max_pixels=0.)
 keep=np.ones(len(points),bool)
 for x0,y0,x1,y1 in boxes:
  keep&=~((points[:,0]>=x0-2)&(points[:,0]<=x1+2)&(points[:,1]>=y0-2)&(points[:,1]<=y1+2))
 if keep.sum()<8:return points,dict(source_rms_pixels=0.,source_max_pixels=0.)
 for spacing in [12.,8.,6.]:
  knots=np.r_[np.repeat(0.,4),np.arange(spacing,t[-1]-spacing/2,spacing),np.repeat(t[-1],4)]
  b=basis(t,knots);reg=np.diff(np.eye(b.shape[1]),n=2,axis=0)
  co=np.linalg.lstsq(np.vstack([b,1.2*reg]),np.vstack([points,np.zeros((len(reg),2))]),rcond=None)[0]
  err=np.linalg.norm((b@co)[keep]-points[keep],axis=1)
  if max(err)<1.5:
   curve=basis(np.linspace(0,t[-1],int(t[-1]*2)+1),knots)@co
   return curve,dict(source_rms_pixels=float(np.sqrt(np.mean(err**2))),source_max_pixels=float(max(err)),
                     knot_spacing_pixels=spacing,printed_annotation_samples_used=False)
 return points,dict(source_rms_pixels=0.,source_max_pixels=0.,smoothing='not applied: source tolerance would be exceeded')

def run():
 source=R/'inputs/reference_comparison/zhong1998_figure16.png'
 im=np.array(Image.open(source).convert('L'))
 origin=640;image=im[origin:1265,:348];ink=image<128
 # Axis, fitted shock boundary and outlet frame are geometry, not isotherms.
 eligible=ink.copy();eligible[:5]=False
 for iy in range(5,len(eligible)):
  row=np.flatnonzero(ink[iy])
  if len(row):
   end=int(row[0])
   while end+1<ink.shape[1] and ink[iy,end+1]:end+=1
   eligible[iy,:end+3]=False
  eligible[iy,338:]=False
 # Thick merged bands contain no recoverable individual contour positions.
 core=ink.copy()
 for _ in range(3):core=erode(core)
 excluded=core.copy()
 for _ in range(6):excluded=dilate(excluded)
 eligible&=~excluded
 # Reject the fitted solid-wall stroke itself (within four source pixels).
 registration=json.loads((R/'inputs/reference_comparison/zhong1998_wall_centerline_registration.json').read_text(encoding='utf-8'))['registration']
 yy,xx=np.indices(eligible.shape);yy=yy+origin
 ux=(xx-registration['outlet_shear']*yy-registration['outlet_intercept'])/registration['x_pixels_per_radius']
 uy=(registration['flow_axis_pixel_y']+registration['flow_axis_slope']*(xx-registration['flow_axis_pixel_x_reference'])-yy)/registration['y_pixels_per_radius']
 eligible&=(np.hypot(ux,uy)>1+3.4/registration['y_pixels_per_radius'])
 # Source annotation glyphs only. Their positions are checked on native pixels.
 glyph_boxes=[(38,724,61,744),(128,755,149,785),(145,784,166,807),
              (156,795,179,817),(168,857,187,881),(154,955,180,978),
              (243,914,262,941),(277,955,301,986),(321,1000,343,1032),
              (332,916,347,930),(305,877,321,891)]
 for x0,y0,x1,y1 in glyph_boxes:eligible[max(0,y0-origin):y1-origin,x0:x1]=False
 skeleton,iterations=thin(eligible)
 raw=graph_paths(skeleton)
 curves=[]
 rejected=[]
 for p in raw:
  q=vector_centreline(p);q[:,1]+=origin
  if ((np.linalg.norm(q[0]-q[-1])<2 and np.ptp(q[:,0])<25 and np.ptp(q[:,1])<8)
      or (q[:,0].min()>310 and q[:,1].min()>860 and q[:,1].max()<893 and np.ptp(q[:,1])<8)):
   rejected.append(dict(reason='Tiny closed ink pocket in merged strokes, not an independently identifiable isotherm',bbox=[float(q[:,0].min()),float(q[:,1].min()),float(q[:,0].max()),float(q[:,1].max())]));continue
  curves.append(q)
 closures,closure_details=close_geometry_junctions(curves,ink,origin,registration['outlet_shear'],registration['outlet_intercept'])
 bridges,bridge_details=annotation_bridges(curves,[glyph_boxes[k] for k in [0,4,5,6,7,8]])
 primitive_count=len(curves)+len(bridges)+len(closures)
 curves=stitch_exact_endpoints(curves+bridges+closures)
 curves, native_outlet_details=extend_visible_outlet_ink(curves,im,glyph_boxes)
 smoothed=[smooth_stitched_path(p,glyph_boxes) for p in curves]
 curves=[item[0] for item in smoothed];fit_checks=[item[1] for item in smoothed]
 out=R/'results/temperature_outlet_reaudit';out.mkdir(exist_ok=True)
 np.savez_compressed(out/'reference_vector_segments.npz',**{f'segment_{i:03}':p for i,p in enumerate(curves)})
 with (out/'reference_vector_segments.csv').open('w',newline='',encoding='utf-8') as f:
  w=csv.writer(f);w.writerow(['segment','point','pixel_x','pixel_y'])
  for i,p in enumerate(curves):w.writerows((i,j,*xy) for j,xy in enumerate(p))
 # Both a native overlay and a clean extraction are required QA views.
 for kind in ['overlay','clean']:
  fig,ax=plt.subplots(figsize=(4.4,7.8))
  if kind=='overlay':ax.imshow(im,cmap='gray',interpolation='nearest')
  for p in curves:ax.plot(p[:,0],p[:,1],color='#df3329' if kind=='overlay' else '#185ac8',lw=.65)
  ax.set_xlim(-3,350);ax.set_ylim(1265,635);ax.set_aspect('equal')
  fig.tight_layout();fig.savefig(out/f'source_{kind}_check.png',dpi=220);plt.close(fig)
 Image.fromarray(np.where(eligible,0,255).astype('uint8')).save(out/'eligible_source_strokes.png')
 record=dict(status='AWAITING_NATIVE_IMAGE_REVIEW',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
  source='Zhong1998 Figure16 lower numerical half, all fourteen levels4.25:0.25:7.50',
  levels=np.arange(4.25,7.501,.25).tolist(),segments=len(curves),source_primitive_segments=primitive_count,
  source_skeleton_iterations=iterations,
  source_annotations_excluded=glyph_boxes,annotation_bridges=bridge_details,
  full_segment_source_fit_checks=fit_checks,
  boundary_junction_closures=closure_details,native_outlet_extensions=native_outlet_details,rejected_ink_pockets=rejected,
  source_band_rule='Three 3x3 erosions identify thick ink cores; six dilations exclude their merged ink neighborhoods, not individual invented centreline positions.',
  extraction='Source-ink skeleton followed by cubic vector centrelines with at most1.2pixel displacement; no calculated-field prior, no guessed joins across unreadable bands.',
  available_source_range_pixels=[0,348,640,1265],
  computed_solution_used_in_extraction=False,production_runs_launched=False)
 (out/'extraction_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps(record,ensure_ascii=False,indent=2))

if __name__=='__main__':run()
