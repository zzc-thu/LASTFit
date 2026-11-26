"""Digitise the upper spectral panel of Zhong (1998), Figure16.

The source caption attributes this upper panel to Kopriva [50]. It must not be
labelled as Zhong's fifth-order result. A source-only geometry calibration and
vertical reflection allow comparison on the established negative-y display.
"""
from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as h
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from recover_temperature_outlet_segments import recover,smooth_recovered_run,source_c1_join

OUT=R/'results/temperature_kopriva_upper'
SOURCE=R/'inputs/reference_comparison/zhong1998_figure16.png'

def runs(a):
    ids=np.flatnonzero(a)
    return [q for q in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(q)]

def bridge_endpoints(curves,boxes):
    """C1 source-only bridges under numerals and tiny scan interruptions."""
    details=[]
    for box in boxes+[None]*12:
        candidates=[]
        endpoints=[]
        for i,p in enumerate(curves):
            for reverse in [False,True]:
                q=p[::-1] if reverse else p;pt=q[0]
                # Outward tangent, estimated over several native source pixels.
                v=pt-q[min(18,len(q)-1)];v/=np.linalg.norm(v)
                if box is None or box[0]-6<=pt[0]<=box[2]+6 and box[1]-6<=pt[1]<=box[3]+6:
                    endpoints.append((i,reverse,pt,v))
        for a in range(len(endpoints)):
            for b in range(a+1,len(endpoints)):
                i,rev,p,u=endpoints[a];j,rev2,q,v=endpoints[b];span=np.linalg.norm(q-p)
                if i==j or span<1 or span>(70 if box else 11):continue
                if np.dot(u,q-p)/span<.65 or np.dot(v,p-q)/span<.65:continue
                if np.dot(u,-v)<.55:continue
                candidates.append((span,a,b))
        if not candidates:continue
        _,a,b=min(candidates);i,rev,p,u=endpoints[a];j,rev2,q,v=endpoints[b]
        t=np.linspace(0,1,max(30,int(np.linalg.norm(q-p)*3)))[:,None];span=np.linalg.norm(q-p)
        link=(2*t**3-3*t*t+1)*p+(t**3-2*t*t+t)*u*span+(-2*t**3+3*t*t)*q-(t**3-t*t)*v*span
        first=curves[i][::-1] if not rev else curves[i]
        second=curves[j][::-1] if rev2 else curves[j]
        curves[i]=np.vstack([first,link[1:-1],second]);curves.pop(j)
        details.append(dict(kind='printed_numeral' if box else 'short_scan_gap',source_box=box,
            endpoints=[p.tolist(),q.tolist()],length_pixels=float(span),computed_field_used=False))
    return curves,details

def recover_outlet_tails(curves,image,reg):
    specs=[dict(name='first_upper_return',start=300,end=350,edge='bottom',anchors=[(300,873),(304,874),(332,876.5),(348,876.5)]),
           dict(name='second_upper_return',start=320,end=350,edge='top',anchors=[(320,882),(332,882.5),(344,882),(348,881.5)]),
           dict(name='third_upper_return',start=320,end=350,edge='bottom',anchors=[(320,889.5),(332,888.5),(340,887.5),(348,887.5)]),
           dict(name='fourth_upper_return',start=342,end=352,edge='centre',anchors=[(342,896),(346,895.5),(350,894.5),(352,894.5)])]
    details=[]
    for spec in specs:
        rows=recover(image<128,spec['anchors'],spec['start'],spec['end'],spec['edge'])
        valid=[q for q in rows if q['y'] is not None]
        # These short downstream parts are almost horizontal. A linear source
        # trend avoids a polynomial fitting raster noise and curling at the
        # outlet. The U turn itself remains the traced curved source segment.
        xx=np.array([p['x'] for p in valid]);yy=np.array([p['y'] for p in valid])
        weights=np.array([1 if p['kind']=='isolated_native_run_centre' else .5 for p in valid])
        co=np.polynomial.polynomial.polyfit(xx-spec['start'],yy,1,w=weights)
        fitted=np.polynomial.polynomial.polyval(xx-spec['start'],co)
        assert np.max(np.abs(fitted-yy))<2.1
        x=np.linspace(xx[0],xx[-1],int((xx[-1]-xx[0])*3)+1)
        curve=np.c_[x,np.polynomial.polynomial.polyval(x-spec['start'],co)]
        target=curve[0];options=[]
        for i,p in enumerate(curves):
            for rev in [False,True]:
                q=p[::-1] if rev else p;dist=np.linalg.norm(q-target,axis=1)
                j=int(np.argmin(dist))
                if dist[j]<2.5 and np.linalg.norm(q[-1]-target)<25:options.append((dist[j],i,rev,j))
        if not options:raise RuntimeError(('No matching source branch',spec,target))
        _,i,rev,j=min(options);q=curves[i][::-1] if rev else curves[i]
        curves[i]=source_c1_join(q,curve,j)
        details.append(dict(**spec,source_readings=rows,source_fit_max_pixels=float(np.max(np.abs(fitted-yy))),
            rule='Recover isolated native centres or visible-edge centres; fit a local linear source trend for the nearly horizontal tail and use a C1 join to the traced U turn.'))
    return curves,details

def extend_to_geometry(curves,reg):
    details=[];result=[]
    for i,p in enumerate(curves):
        for rev in [False,True]:
            q=p[::-1] if rev else p;end=q[-1]
            subset=q[max(0,len(q)-25):];tt=np.r_[0,np.cumsum(np.linalg.norm(np.diff(subset,axis=0),axis=1))]
            co=np.polynomial.polynomial.polyfit(tt,subset,1);v=co[1];v/=np.linalg.norm(v)
            target=None;kind=None
            if end[0]>343 and v[0]>.25:
                length=(reg['outlet_shear']*end[1]+reg['outlet_intercept']-end[0])/(v[0]-reg['outlet_shear']*v[1])
                if 0<length<16:target=end+v*length;kind='source outlet'
            ay=reg['flow_axis_pixel_y']+reg['flow_axis_slope']*(end[0]-50)
            if end[1]-ay<9 and v[1]<-.2:
                length=(ay-end[1])/(v[1]-reg['flow_axis_slope']*v[0])
                if 0<length<12:target=end+v*length;kind='source symmetry axis'
            if target is not None:
                extension=np.linspace(end,target,40);new=np.vstack([q,extension[1:]])
                p=new[::-1] if rev else new
                details.append(dict(segment=i,boundary=kind,start=end.tolist(),end=target.tolist(),
                    rule='Short continuation from the local source tangent to its independently calibrated boundary.',computed_field_used=False))
        result.append(p)
    return result,details

def geometry(im):
    outlet=[]
    for y in range(15,365):
        q=runs(im[y,340:375]<128)
        if q:
            p=q[-1]+340
            if 2<=len(p)<=6:outlet.append([y,float(p.mean())])
    outlet=np.array(outlet);m,b=np.polyfit(outlet[:,0],outlet[:,1],1)
    axis=[]
    for x in range(10,95):
        ys=np.flatnonzero(im[635:647,x]<128)+635
        if 2<=len(ys)<=6 and np.all(np.diff(ys)==1):axis.append([x,float(ys.mean())])
    axis=np.array(axis);wall=[]
    for x in range(175,356):
        groups=runs(im[300:633,x]<128)
        if not groups:continue
        p=groups[-1]+300;normal_y=(640-p.mean())/245
        if 2.0<=len(p)*normal_y<=6.0:
            wall.append([x,float(p.mean()),float((len(p)-1)*normal_y/2)])
    wall=np.array(wall);half=float(np.median(wall[:,2]))
    inner=[]
    for y in range(440,615):
        a=np.flatnonzero(im[y,:375]<128)
        if len(a):inner.append([float(a[-1]),y])
    inner=np.array(inner)
    def distance(points,p):
        rx,ry,slope,axis50=p;x,y=points.T
        u=(x-m*y-b)/rx;v=(axis50+slope*(x-50)-y)/ry;rad=np.hypot(u,v)
        gx=(u/rx+v*slope/ry)/rad;gy=(-u*m/rx-v/ry)/rad
        return (rad-1)/np.hypot(gx,gy)
    def residual(p):
        return np.r_[distance(wall[:,:2],p),distance(inner,p)+half,
                     (p[3]+p[2]*(axis[:,0]-50)-axis[:,1])/.5]
    p=np.array([252.,243.,0.,640.])
    for _ in range(40):
        res=residual(p);steps=[.001,.001,.000001,.001];jac=[]
        for i,step in enumerate(steps):
            trial=p.copy();trial[i]+=step;jac.append((residual(trial)-res)/step)
        delta=np.linalg.lstsq(np.array(jac).T,-res,rcond=None)[0]
        for weight in [1,.5,.25,.125,.0625]:
            trial=p+weight*delta
            if np.mean(residual(trial)**2)<np.mean(res**2):p=trial;break
        else:break
        if np.linalg.norm(delta)<1e-8:break
    rx,ry,slope,axis50=p
    native=dict(flow_axis_pixel_y=float(axis50),flow_axis_pixel_x_reference=50.,
        flow_axis_slope=float(slope),outlet_shear=float(m),outlet_intercept=float(b),
        x_pixels_per_radius=float(rx),y_pixels_per_radius=float(ry))
    # Y'=1280-Y is just a vertical source-image reflection; no curve fitting.
    reflected=dict(native,flow_axis_pixel_y=float(1280-axis50),flow_axis_slope=float(-slope),
        outlet_shear=float(-m),outlet_intercept=float(b+1280*m))
    metrics=dict(wall_centres_rms_pixels=float(np.sqrt(np.mean(distance(wall[:,:2],p)**2))),
        inner_edge_offset_rms_pixels=float(np.sqrt(np.mean((distance(inner,p)+half)**2))),
        outlet_rms_pixels=float(np.sqrt(np.mean((outlet[:,1]-np.polyval([m,b],outlet[:,0]))**2))),
        wall_centre_max_pixels=float(abs(distance(wall[:,:2],p)).max()))
    fig,ax=plt.subplots(figsize=(6,6));ax.imshow(im,cmap='gray',interpolation='nearest')
    phi=np.linspace(0,np.pi/2,500);u=-np.cos(phi);v=np.sin(phi)
    A=np.array([[1,-m],[slope,-1.]])
    xy=np.linalg.solve(A,np.c_[rx*u+b,ry*v-axis50+50*slope].T).T
    ax.plot(xy[:,0],xy[:,1],color='#e43828',lw=.9);ax.scatter(wall[:,0],wall[:,1],s=3,c='#1c9e66')
    ax.set_xlim(85,366);ax.set_ylim(655,380);ax.set_aspect('equal');fig.tight_layout()
    fig.savefig(OUT/'source_geometry_check.png',dpi=180);plt.close(fig)
    record=dict(status='AWAITING_GEOMETRY_QA',registration=reflected,native_registration=native,
        metrics=metrics,source_features=dict(wall_centres=len(wall),inner_edge_points=len(inner),axis_points=len(axis),outlet_points=len(outlet)),
        half_wall_stroke_pixels=half,temperature_contours_used=False,computed_field_used=False,
        reflection='pixel_y_reflected=1280-pixel_y_native; physical y is reflected for the negative-y display')
    (OUT/'registration.json').write_text(json.dumps(record,indent=2),encoding='utf8')
    return reflected

def main():
    OUT.mkdir(exist_ok=True)
    im=np.array(Image.open(SOURCE).convert('L'));reg=geometry(im)
    mirrored=np.full((1281,im.shape[1]),255,dtype='uint8');mirrored[640:1281]=im[:641][::-1]
    Image.fromarray(mirrored).save(OUT/'upper_source_reflected.png')
    origin=640;ink=mirrored[origin:1281,:365]<128;eligible=ink.copy();eligible[:5]=False
    for iy in range(5,len(ink)):
        hit=np.flatnonzero(ink[iy])
        if len(hit):
            hi=int(hit[0])
            while hi+1<ink.shape[1] and ink[iy,hi+1]:hi+=1
            eligible[iy,:hi+2]=False
        eligible[iy,350:]=False
    # Two adjacent horizontal strokes touch near the coarse outlet frame.
    # Remove their skeleton junction and recover their centres independently.
    eligible[879-origin:892-origin,332:]=False
    core=ink.copy()
    for _ in range(3):core=h.erode(core)
    for _ in range(3):core=h.dilate(core)
    eligible&=~core
    yy,xx=np.indices(eligible.shape);yy+=origin
    ux=(xx-reg['outlet_shear']*yy-reg['outlet_intercept'])/reg['x_pixels_per_radius']
    uy=(reg['flow_axis_pixel_y']+reg['flow_axis_slope']*(xx-50)-yy)/reg['y_pixels_per_radius']
    eligible &= np.hypot(ux,uy)>1+2.8/reg['y_pixels_per_radius']
    boxes=[(64,785,106,812),(126,932,165,958),(240,1080,280,1110)]
    for x0,y0,x1,y1 in boxes:eligible[y0-origin:y1-origin,x0:x1]=False
    skeleton,iterations=h.thin(eligible);raw=h.graph_paths(skeleton);curves=[]
    for q in raw:
        q=h.vector_centreline(q);q[:,1]+=origin
        if np.linalg.norm(q[0]-q[-1])<2 and np.ptp(q[:,0])<22 and np.ptp(q[:,1])<8:continue
        curves.append(q)
    curves,bridge_details=bridge_endpoints(curves,boxes)
    curves,outlet_details=recover_outlet_tails(curves,mirrored,reg)
    curves,boundary_details=extend_to_geometry(curves,reg)
    smoothed=[h.smooth_stitched_path(p,[]) for p in curves]
    curves=[q[0] for q in smoothed]
    np.savez_compressed(OUT/'reference_vector_segments.npz',**{f'segment_{i:03}':p for i,p in enumerate(curves)})
    with (OUT/'reference_vector_segments.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['segment','point','reflected_pixel_x','reflected_pixel_y'])
        for i,p in enumerate(curves):w.writerows((i,j,*xy) for j,xy in enumerate(p))
    for name,xlim,ylim,size in [('source_full_overlay',(-3,368),(1282,635),(4.5,7.8)),
                                ('source_outlet_overlay',(235,366),(912,864),(7.0,3.2))]:
        fig,ax=plt.subplots(figsize=size);ax.imshow(mirrored,cmap='gray',interpolation='nearest')
        for p in curves:ax.plot(p[:,0],p[:,1],color='#db3327',lw=.75)
        ax.set_xlim(*xlim);ax.set_ylim(*ylim);ax.set_aspect('equal');fig.tight_layout()
        fig.savefig(OUT/(name+'.png'),dpi=200);plt.close(fig)
    record=dict(status='AWAITING_NATIVE_SOURCE_QA',source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        source='Upper spectral panel from Kopriva [50], reproduced in Zhong (1998), Figure16, printed page694.',
        attribution_verified_in_caption=True,source_panel='upper',label='Kopriva (spectral)',
        levels=np.arange(4.25,7.501,.25).tolist(),source_annotations_excluded=boxes,annotation_bridges=bridge_details,
        recovered_outlet_tails=outlet_details,boundary_continuations=boundary_details,
        source_components=len(curves),skeleton_iterations=iterations,source_fit_checks=[q[1] for q in smoothed],
        reference_registration='registration.json',computed_field_used=False,per_contour_alignment=False,
        local_interpolation_from_source_only=True,production_runs_launched=False,paper_replaced=False)
    (OUT/'extraction_manifest.json').write_text(json.dumps(record,indent=2),encoding='utf8')
    print('Source upper spectral panel:',len(curves),'vector components; geometry',reg)

if __name__=='__main__':main()
