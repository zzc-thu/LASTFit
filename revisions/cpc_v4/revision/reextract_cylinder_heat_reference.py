from pathlib import Path
import sys,json,csv
from collections import deque
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image,ImageDraw
root=R/'inputs/reference_reextraction';im=Image.open(root/'kopriva1994_page21.png').convert('L');a=np.asarray(im);mask=a<128
def linefit_horizontal(lo,hi):
    xx=np.arange(850,2000);yy=[]
    for x in xx:
        ys=np.where(mask[lo:hi,x])[0]+lo;yy.append(np.median(ys) if len(ys) else np.nan)
    yy=np.array(yy);keep=np.isfinite(yy)
    for _ in range(4):
        c=np.polyfit(xx[keep],yy[keep],1);keep=np.isfinite(yy)&(abs(yy-np.polyval(c,xx))<3)
    return c
def linefit_vertical(lo,hi):
    yy=np.arange(390,1140);xx=[]
    for y in yy:
        xs=np.where(mask[y,lo:hi])[0]+lo;xx.append(np.median(xs) if len(xs) else np.nan)
    xx=np.array(xx);keep=np.isfinite(xx)
    for _ in range(4):
        c=np.polyfit(yy[keep],xx[keep],1);keep=np.isfinite(xx)&(abs(xx-np.polyval(c,yy))<3)
    return c
top=linefit_horizontal(305,340);bottom=linefit_horizontal(1160,1190)
left=linefit_vertical(820,842);right=linefit_vertical(2012,2040)
def intersection(h,v):
    x=(v[0]*h[1]+v[1])/(1-v[0]*h[0]);return np.array([x,np.polyval(h,x)])
corners=[intersection(bottom,left),intersection(bottom,right),intersection(top,left),intersection(top,right)]
M=[];v=[]
for (x,y),(u,w) in zip(corners,[(0,0),(1,0),(0,1),(1,1)]):
    M += [[x,y,1,0,0,0,-u*x,-u*y],[0,0,0,x,y,1,-w*x,-w*y]];v += [u,w]
H=np.r_[np.linalg.solve(M,v),1.].reshape(3,3)
def chart(x,y):
    z=H@np.stack(np.broadcast_arrays(x,y,np.ones_like(x)),axis=0).reshape(3,-1);z=z[:2]/z[2:3];return z[0]*100,z[1]*6000
x0=corners[0][0];x1=corners[1][0]
xx=np.arange(int(x0+14),int(x0+.90*(x1-x0)));ymin,ymax=335,1155
cost=(a[ymin:ymax+1,xx].astype(float)/255)**2*20;back=np.zeros((len(xx),cost.shape[0]),np.int8)
val=np.full(cost.shape[0],np.inf);val[:110]=cost[:110,0]
shifts=np.arange(-1,7)
for k in range(1,len(xx)):
    candidates=[]
    for d in shifts:
        c=val.copy() if d==0 else np.r_[np.full(d,np.inf),val[:-d]] if d>0 else np.r_[val[1:],np.inf]
        candidates.append(c+.025*d*d)
    candidates=np.stack(candidates);idx=np.argmin(candidates,axis=0);val=np.min(candidates,axis=0)+cost[:,k];back[k]=shifts[idx]
j=int(np.argmin(val));yy=np.empty(len(xx));yy[-1]=j+ymin
for k in range(len(xx)-1,0,-1):j-=int(back[k,j]);yy[k-1]=j+ymin
smooth=np.empty(len(xx))
for k in range(len(xx)):
    lo=min(max(k-15,0),len(xx)-31);sl=slice(lo,lo+31);smooth[k]=np.polynomial.polynomial.polyfit(xx[sl]-xx[k],yy[sl],3)[0]
theta,q=chart(xx,smooth)
# An even near-stagnation fit is used solely to read the reference Q(0).
near=theta<6;q0=float(np.polynomial.polynomial.polyfit(theta[near]**2,q[near],1)[0])
# Isolated open circles are experimental symbols; connected/ambiguous ones are
# not guessed. Source-image coordinate bounds and every selected symbol retained.
roi=mask[335:1155,822:1950].copy();visited=np.zeros_like(roi);components=[]
for y,x in np.argwhere(roi):
    if visited[y,x]:continue
    points=[];todo=deque([(int(y),int(x))]);visited[y,x]=True
    while todo:
        yy0,xx0=todo.popleft();points.append((xx0,yy0))
        for dy,dx in [(1,0),(-1,0),(0,1),(0,-1),(1,1),(1,-1),(-1,1),(-1,-1)]:
            ny,nx=yy0+dy,xx0+dx
            if 0<=ny<roi.shape[0] and 0<=nx<roi.shape[1] and roi[ny,nx] and not visited[ny,nx]:visited[ny,nx]=True;todo.append((ny,nx))
    pts=np.array(points);lo=pts.min(axis=0);hi=pts.max(axis=0);size=hi-lo+1
    if not (35<=len(pts)<=450 and 12<=min(size)<=35 and max(size)/min(size)<1.35):continue
    centre=(lo+hi)/2+np.array([822,335]);t0,qv=chart(np.array([centre[0]]),np.array([centre[1]]));t0,qv=float(t0[0]),float(qv[0])
    if not (0<t0<95 and 0<qv<6100):continue
    if (t0>48 and qv>4300) or (t0<38 and qv<3450):continue
    ix,iy=int(centre[0]),int(centre[1]);radius=max(2,int(min(size)*.2))
    if np.mean(mask[iy-radius:iy+radius+1,ix-radius:ix+radius+1])>.25:continue
    components.append(dict(x=float(centre[0]),y=float(centre[1]),theta=t0,heatflux=qv,width=int(size[0]),height=int(size[1]),pixels=len(pts)))
components.sort(key=lambda d:d['theta'])
visual=im.convert('RGB');draw=ImageDraw.Draw(visual);draw.line(list(zip(xx,smooth)),fill='red',width=3)
for i,c in enumerate(components):
    x,y=c['x'],c['y'];draw.rectangle((x-17,y-17,x+17,y+17),outline='blue',width=2);draw.text((x+18,y-12),str(i+1),fill='blue')
visual.crop((700,220,2110,1240)).save(root/'kopriva_fig8_extraction_check.png')
with (root/'kopriva_fig8_spectral.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['theta_deg','heatflux_W_m2','heatflux_over_Q0']);w.writerows(zip(theta,q,q/q0))
with (root/'kopriva_fig8_experimental_symbols.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(components[0]) if components else ['x']);w.writeheader();w.writerows(components)
np.savez_compressed(root/'kopriva_cylinder_heatflux.npz',theta=theta,spectral_q=q,spectral_q0=q0,
                  experimental_theta=np.array([c['theta'] for c in components]),experimental_q=np.array([c['heatflux'] for c in components]))
meta=dict(source='Kopriva1994ICASE94-73,PDFpage21/printed17,Figure8',calibration_corners=[p.tolist() for p in corners],source_to_chart_homography=H.tolist(),
          reference_spectral_Q0_W_m2=q0,experimental_symbols_identified=len(components),points=components,
          current_status='AWAITING_NATIVE_IMAGE_REVIEW',ambiguous_or_connected_symbols_not_inferred=True,
          reference_plot_conditions=dict(Mach=5.73,Re=2050,Tinf_Rankine=71.4,Pr=.78,Twall_ratio=5.3),
          absolute_radius_not_confirmed_in_report=True,normalized_shape_comparison_only=True,
          pixel_reading_uncertainty_is_not_experimental_uncertainty=True)
(root/'kopriva_fig8_extraction_manifest.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
