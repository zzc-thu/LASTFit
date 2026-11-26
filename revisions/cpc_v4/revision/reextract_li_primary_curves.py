"""Trace the solid Li curves in the native Fig3 bitmap, independently of CFD data."""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image,ImageDraw
root=R/'inputs/reference_reextraction';a=np.array(Image.open(root/'li2008_figure3.png').convert('L'))
traces={};calibrations={};visual=Image.fromarray(a).convert('RGB');draw=ImageDraw.Draw(visual)
for name,xframe,tick_guesses,bottom_guess in [('leeward',178,[597,1014,1431],954),('windward',1906,[2324,2741,3158],955)]:
    tickx=[]
    for guess in tick_guesses:
        columns=np.arange(guess-14,guess+15);count=(a[bottom_guess-21:bottom_guess+19,columns]<90).sum(axis=0)
        weight=np.maximum(count-np.min(count),0);tickx.append(float(np.dot(columns,weight)/weight.sum()))
    xscale,x0=np.polyfit([1,2,3],tickx,1)
    yvalues=[];pvalues=[0,10,20,30,40,50]
    for p in pvalues:
        centre=bottom_guess-p*(bottom_guess-32)/50;rows=np.arange(int(centre-9),int(centre+10))
        count=(a[rows,xframe-4:xframe+25]<90).sum(axis=1);weight=np.maximum(count-np.min(count),0)
        yvalues.append(float(np.dot(rows,weight)/weight.sum()))
    pscale,pintercept=np.polyfit(yvalues,pvalues,1)
    calibrations[name]=dict(s_ticks=[1,2,3],source_x_ticks=tickx,pressure_ticks=pvalues,source_y_ticks=yvalues,
                            x_origin=float(x0),pixels_per_s=float(xscale),pressure_per_pixel=float(pscale),pressure_intercept=float(pintercept))
    ymin,ymax=50,945
    xx=np.arange(int(x0+12),int(x0+3.26*xscale))
    cost=(a[ymin:ymax+1,xx].astype(float)/255.)**2*20
    length=len(xx);height=cost.shape[0];back=np.zeros((length,height),np.uint8)
    val=np.full(height,np.inf);val[:120]=cost[:120,0]
    for k in range(1,length):
        candidates=[]
        for shift in range(7):
            shifted=val.copy() if shift==0 else np.r_[np.full(shift,np.inf),val[:-shift]]
            candidates.append(shifted+.025*shift**2)
        candidates=np.stack(candidates);ind=np.argmin(candidates,axis=0)
        val=np.take_along_axis(candidates,ind[None,:],axis=0)[0]+cost[:,k]
        back[k]=ind
    end=np.arange(max(0,880-ymin),height);y=int(end[np.argmin(val[end])]);ys=np.empty(length,dtype=int);ys[-1]=y
    for k in range(length-1,0,-1):y-=int(back[k,y]);ys[k-1]=y
    yp=ys.astype(float)+ymin
    # Refine to each dark run's centre; all operations remain in source pixels.
    for k,x in enumerate(xx):
        j=int(yp[k]);lo=j;hi=j
        while lo>ymin and a[lo-1,x]<170:lo-=1
        while hi<ymax and a[hi+1,x]<170:hi+=1
        if hi-lo<=14 and a[j,x]<170:
            w=255.-a[lo:hi+1,x].astype(float);yp[k]=np.dot(np.arange(lo,hi+1),w)/w.sum()
    fits=[]
    for width in [21,31,41]:
        smooth=np.empty(length)
        for k in range(length):
            lo=min(max(k-width//2,0),length-width);sl=slice(lo,lo+width)
            c=np.polynomial.polynomial.polyfit(xx[sl]-xx[k],yp[sl],3);smooth[k]=c[0]
        fits.append(smooth)
    s=(xx-x0)/xscale;pressure=pscale*fits[1]+pintercept
    rawp=pscale*yp+pintercept
    traces[name]=dict(s=s,pressure=pressure,raw=rawp,source_x=xx,source_y=yp,
                      sensitivity=np.max(np.abs(np.stack(fits)-fits[1]),axis=0)*abs(pscale),
                      pressure_w21=pscale*fits[0]+pintercept,pressure_w41=pscale*fits[2]+pintercept)
    for x,y in zip(xx,yp):draw.point((int(x),int(round(y))),fill=(230,0,0))
    with (root/f'Li2008_fig3_{name}_primary_trace.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['s_over_rn','p_over_pinf','source_x_px','source_y_px','raw_pressure','window_sensitivity']);w.writerows(zip(s,pressure,xx,yp,rawp,traces[name]['sensitivity']))
visual.save(root/'li2008_figure3_trace_overlay.png')
s=np.linspace(.05,3.08,250);delta=np.interp(s,traces['windward']['s'],traces['windward']['pressure'])-np.interp(s,traces['leeward']['s'],traces['leeward']['pressure'])
np.savez_compressed(root/'li2008_primary_curves.npz',**{n+'_'+k:v for n,d in traces.items() for k,v in d.items()},difference_s=s,wind_minus_lee=delta)
meta=dict(source='Li2008 Fig3 native3425x1174 bitmap, xref293, PDFpage4/printed2902',source_image_sha256=hashlib.sha256((root/'li2008_figure3.png').read_bytes()).hexdigest(),
          axis_calibration=calibrations,
          axis_note='Calibrated each panel independently from its labeled ticks, not an assumed right-frame value. The image extends to abouts=3.6, not3.5.',
          curve_identity='Solid current numerical simulation=Li; open circles=other shock-fitting code, not Li solid curve',
          algorithm='Monotone source-pixel path (no present-solution prior), dark-run centre, degree3 local coordinate fit over31 source columns;21/41-column sensitivity retained',
          max_trace_window_sensitivity={n:float(d['sensitivity'].max()) for n,d in traces.items()},
          peak_reference_difference=float(delta.max()),peak_difference_s=float(s[np.argmax(delta)]),
          status='AWAITING_NATIVE_IMAGE_OVERLAY_REVIEW',not_experimental_uncertainty=True)
(root/'li2008_reextraction_manifest.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
