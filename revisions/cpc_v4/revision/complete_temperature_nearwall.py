"""Complete native-source near-wall strokes without shortening old ends.

Python figure contract: expose original/previous/revised source pixels, preserve
the native readable stroke length, distinguish glyph interpolation and visible
edge estimates, remove only spurious endpoint hooks. No calculated field used.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv,qp_admm
from crossvalidate_temperature_panels import physical,topology
BASE=R/'results/temperature_transition_review'
OUT=R/'results/temperature_nearwall_complete'
FIG=R/'figures_new/short_completion'
GLYPHS=dict(Kopriva=[(64,785,106,812)],Zhong=[(128,755,149,785),(145,784,166,807),(156,795,179,817)])

def excluded(x,y,boxes):return any(x0-1<=x<=x1+1 and y0-1<=y<=y1+1 for x0,y0,x1,y1 in boxes)

def observation(image,y,pred,slope,boxes,allow_edge=False):
    if excluded(pred,y,boxes):return None
    yy=int(round(y));ids=np.flatnonzero(image[yy,:370]<128)
    runs=[a for a in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(a)]
    options=[]
    for a in runs:
        centre=(a[0]+a[-1])/2;normal_width=len(a)/np.sqrt(1+slope*slope)
        if abs(centre-pred)<3.5 and 1.4<=normal_width<=6.5:
            options.append((abs(centre-pred),centre,1.,'isolated_native_centre',normal_width))
        elif allow_edge and 6.5<normal_width<13:
            # On this side the wall is to the right. The left visible edge
            # still gives an estimate, not an independently read line centre.
            edgecentre=float(a[0]+1.5*np.sqrt(1+slope*slope))
            if abs(edgecentre-pred)<3:
                options.append((abs(edgecentre-pred)+.4,edgecentre,.35,'visible_outer_edge_estimate',normal_width))
    options.sort()
    if not options:return None
    if len(options)>1 and options[1][0]-options[0][0]<.65:return None
    _,x,w,kind,width=options[0]
    return dict(x=float(x),y=float(yy),weight=w,kind=kind,normal_ink_width=float(width))

def refit(q,image,g,boxes,level,name,span=36.,neighbour=None,head_slope_guide=None):
    # The independent coordinate y increases from the wall into the fluid
    # along these eight branches. Keeping the old y extent prevents cutting.
    yold=float(q[0,1]);j=int(np.searchsorted(np.maximum.accumulate(q[:,1]),yold+span))
    j=min(max(j,30),len(q)-12)
    while j>10 and np.min(np.diff(q[:j+1,1]))<-.03:j-=1
    if j<=10:raise RuntimeError(('nonmonotone near-wall source segment',name,level))
    ymax=float(q[j,1]);qbase=q[:j+1]
    # Estimate the incoming direction beyond any old endpoint curl or glyph.
    lower_kink=name=='Zhong' and level==5.75
    selected=(qbase[:,1]>yold+(8 if lower_kink else 1))&(qbase[:,1]<yold+(24 if lower_kink else 13))
    if selected.sum()<6:selected=np.arange(len(qbase))>len(qbase)//3
    trend=np.polynomial.polynomial.polyfit(qbase[selected,1]-yold,qbase[selected,0],1)
    trend=np.r_[trend,0.]
    records=[];ystart=yold;gap=0;edges=0;annotation_rows=[]
    for y in np.arange(np.floor(yold),max(645.,yold-45)-.1,-1):
        dy=y-yold;pred=float(np.polynomial.polynomial.polyval(dy,trend));slope=float(trend[1]+2*trend[2]*dy)
        if abs(slope)>3:break
        xy=physical(np.array([[pred,y]]),g)[0]
        if np.hypot(xy[0]-1,xy[1])<1.007:break
        obs=observation(image,y,pred,slope,boxes,allow_edge=True)
        if obs is None:
            # A labelled short interruption is retained as interpolation. It
            # is not accepted as a new measured centre or silently truncated.
            if excluded(pred,y,boxes) and gap<40:
                # Preserve the obscured continuation through a complete glyph
                # instead of stopping at its first pixel. This is reconstructed
                # from the adjoining source trend, not a measured source point.
                annotation_rows.append([pred,float(y)]);ystart=min(ystart,y)
                gap+=1;continue
            break
        if obs['kind']=='visible_outer_edge_estimate':
            edges+=1
            if edges>6:break
        records.append(obs);ystart=min(ystart,y);gap=0
    # Also read the entire current segment, including the screenshot's kink.
    for y in np.arange(np.ceil(ystart),ymax,.5):
        pred=float(np.interp(y,qbase[:,1],qbase[:,0]))
        if y<yold:pred=float(np.polynomial.polynomial.polyval(y-yold,trend))
        slope=float(np.gradient(qbase[:,0],qbase[:,1])[min(len(qbase)-1,np.searchsorted(qbase[:,1],y))])
        obs=observation(image,y,pred,slope,boxes,allow_edge=y<yold+10)
        if obs is not None:records.append(obs)
    # Duplicate integer rows do not add independent evidence.
    for x,y in annotation_rows:
        records.append(dict(x=float(x),y=float(y),weight=.2,kind='adjoining_source_trend_interpolation',normal_ink_width=None))
    rows={}
    for obs in records:
        if not ystart<=obs['y']<=ymax:continue
        if obs['y'] not in rows or obs['weight']>rows[obs['y']]['weight']:rows[obs['y']]=obs
    records=list(rows.values());assert sum(o['weight']>.9 for o in records)>=7,(name,level)
    L=ymax-ystart;nodes=np.arange(10,L-4,10);k=np.r_[np.repeat(0.,4),nodes,np.repeat(L,4)]
    t=np.array([o['y']-ystart for o in records]);B=basis(t,k);obsx=np.array([o['x'] for o in records]);w=np.array([o['weight'] for o in records])
    n=B.shape[1];grid=np.linspace(.001,L-.001,300);D=deriv(grid,k,order=2)*np.sqrt(L/len(grid))
    more=q[max(0,j-8):j+9];delta=more[:,1]-ymax
    co0=np.polynomial.polynomial.polyfit(delta,more[:,0],3)
    C=np.vstack([basis(np.array([L]),k)[0],deriv(np.array([L-1e-6]),k,order=1)[0],
        deriv(np.array([L-1e-6]),k,order=2)[0],deriv(np.array([1e-6]),k,order=2)[0]])
    val=np.array([q[j,0],co0[1],2*co0[2],0.]);candidates=[];attempts=[]
    order_y=None;G=np.empty((0,n));bound=np.empty(0)
    if neighbour is not None:
        low=max(ystart,float(neighbour[0,1]));high=min(ymax,float(neighbour[-1,1]))
        if high-low>1:
            order_y=np.linspace(low,high,120)
            G=basis(order_y-ystart,k);bound=np.interp(order_y,neighbour[:,1],neighbour[:,0])+.8
    if head_slope_guide is not None:
        entry=deriv(np.array([1e-6]),k,order=1)
        masked_t=np.linspace(1e-6,max(1e-5,yold-ystart),100)
        dmasked=deriv(masked_t,k,order=1)
        G=np.vstack([G,entry,-entry,dmasked])
        bound=np.r_[bound,.85*head_slope_guide,-1.15*head_slope_guide,
                    np.full(len(dmasked),.65*head_slope_guide)]
    for penalty in [1280.,320.,80.,20.,5.,1.]:
        A=B*w[:,None];H=A.T@A+penalty*D.T@D+np.eye(n)*1e-10
        K=np.block([[H,C.T],[C,np.zeros((len(C),len(C)))]])
        if not len(G):
            co=np.linalg.lstsq(K,np.r_[A.T@(obsx*w),val],rcond=None)[0][:n]
        else:
            co,_=qp_admm(H,A.T@(obsx*w),G,bound,C,val)
        horizontal_error=abs(B@co-obsx)
        obs_slope=deriv(np.clip(t,1e-6,L-1e-6),k,order=1)@co
        err=horizontal_error/np.sqrt(1+obs_slope**2);strong=w>.9
        attempts.append(dict(penalty=penalty,source_max=float(max(err[strong])),p95=float(np.quantile(err[strong],.95))))
        if max(err[strong])>1.8 or np.quantile(err[strong],.95)>1.3:continue
        tt=np.linspace(0,L,int(L*5)+1);xx=basis(tt,k)@co
        slope=deriv(tt[1:-1],k,order=1)@co
        # This is the diagonal stroke highlighted in the supplied screenshot.
        # Its clear body has a positive slope; do not trace the glyph's stem.
        if name=='Zhong' and level==5.75 and np.min(slope)<.25:continue
        curve=np.c_[xx,tt+ystart]
        # Native geometry remains the only wall reference; no CFD alignment.
        xy=physical(curve,g);radius=np.hypot(xy[:,0]-1,xy[:,1])
        attempts[-1]['min_radius']=float(radius.min())
        if radius.min()<1.001:continue
        candidates.append((curve,dict(source_knots=k.tolist(),x_controls=co.tolist(),source_y_start=ystart,
            old_native_end=q[0].tolist(),new_native_end=curve[0].tolist(),
            source_y_extension_pixels=yold-ystart,source_join=q[j].tolist(),source_join_index=j,
            observations=records,source_centre_max_pixels=float(max(err[strong])),
            source_centre_rms_pixels=float(np.sqrt(np.mean(err[strong]**2))),
            source_horizontal_max_pixels=float(max(horizontal_error[strong])),error_metric='local normal distance from horizontal row centres',
            source_edge_estimate_points=int(sum(o['kind']=='visible_outer_edge_estimate' for o in records)),
            source_trend_interpolation_points=int(sum(o['kind']=='adjoining_source_trend_interpolation' for o in records)),
            glyph_intervals=[b for b in boxes if b[1]<=ymax and b[3]>=ystart],
            annotation_continuation_seed=annotation_rows,
            interpolation_under_glyphs=True,penalty=penalty,
            min_dx_dy=float(np.min(slope)),join_constraint_max=float(np.max(abs(C@co-val))),
            neighbour_min_spacing_pixels=float(np.min(basis(order_y-ystart,k)@co-np.interp(order_y,neighbour[:,1],neighbour[:,0]))) if order_y is not None else None,
            entry_source_direction_guide=head_slope_guide,
            body_radius_min=float(radius.min()),no_shortening=True,CFD_used=False)))
        break
    if not candidates:raise RuntimeError(('No source-supported complete end',name,level,ystart,ymax,attempts))
    curve,check=candidates[-1]
    return np.vstack([curve[:-1],q[j:]]),check

def main():
    OUT.mkdir(exist_ok=True);meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    allsets={};repairs=[]
    for name,panel in meta['panels'].items():
        old=np.load(R/panel['native_source_file']);paths={k:old[k].copy() for k in old.files};g=panel['independent_geometry_registration']
        imagefile=R/('results/temperature_kopriva_upper/upper_source_reflected.png' if name=='Kopriva' else 'inputs/reference_comparison/zhong1998_figure16.png')
        image=np.array(Image.open(imagefile).convert('L'))
        neighbour=None
        for key,e in panel['branch_assignment'].items():
            if e['branch']!='shock_facing' or not 5.5<=e['level']<=7.25:continue
            p=paths[key];ep=physical(p[[0,-1]],g);rad=np.hypot(ep[:,0]-1,ep[:,1]);reverse=int(np.argmin(rad))==1
            q=p[::-1] if reverse else p
            failed=[]
            for span in [24.,18.,12.,36.,48.]:
                try:
                    new,check=refit(q,image,g,GLYPHS[name],e['level'],name,span=span,neighbour=neighbour)
                    check['source_y_fit_span']=span;break
                except (RuntimeError,AssertionError) as error:failed.append(str(error))
            else:raise RuntimeError((name,e['level'],failed))
            paths[key]=new[::-1] if reverse else new
            neighbour=new[new[:,1]<=check['source_join'][1]+1e-8]
            repairs.append(dict(reference=name,component=key,level=e['level'],reverse=reverse,fit=check))
            print(name,e['level'],'extension',check['source_y_extension_pixels'],'centre max',check['source_centre_max_pixels'],flush=True)
        check=topology(paths,g);assert check['passed'],(name,check)
        f=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(f,**paths)
        panel.update(native_source_file=str(f.relative_to(R)),source_vectors_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),topology=check)
        allsets[name]=paths
    common={}
    for name,paths in allsets.items():
        panel=meta['panels'][name]
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,panel['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R'])
        for name,paths in allsets.items():
            panel=meta['panels'][name]
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,panel['independent_geometry_registration'])
                w.writerows([name,key,e['level'],e['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(p,xy)))
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',nearwall_completion_repairs=repairs,
        parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),paper_replaced=False,CFD_field_loaded=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    diagnostics(meta,allsets)

def diagnostics(meta,sets):
    im=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    parent=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    for stem,names,rois in [('target',['Zhong'],[(167,197,795,836)]),
        ('wall',['Kopriva','Zhong'],[(105,240,420,595),(105,235,710,852)])]:
        fig,axs=plt.subplots(len(names),3,figsize=(11,3.7*len(names)),squeeze=False,constrained_layout=True)
        for row,(name,roi) in enumerate(zip(names,rois)):
            old=np.load(R/parent['panels'][name]['native_source_file'])
            for col in range(3):
                ax=axs[row,col];ax.imshow(im,cmap='gray',interpolation='nearest')
                if col:
                    paths=old if col==1 else sets[name]
                    for key in paths:
                        p=paths[key];yy=1280-p[:,1] if name=='Kopriva' else p[:,1]
                        ax.plot(p[:,0],yy,color='#e89526' if col==1 else '#189ee3',lw=.85)
                ax.set(xlim=roi[:2],ylim=(roi[3],roi[2]),title=name+': '+['Original','Previous','Completed'][col]);ax.set_aspect('equal')
        fig.savefig(FIG/f'temperature_nearwall_{stem}_completed_source.png',dpi=230);plt.close(fig)

if __name__=='__main__':main()
