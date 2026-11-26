"""Retain source-visible ends; smooth their transitions on native source pixels.

Contract: restore visible wall-side strokes, use source-edge guided short
continuations only where the line centre merges into wall ink, and refit shock
prefixes as single smooth source curves. Independent references, fixed geometry,
no calculated field loaded. Python image plates + editable comparison exports.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from crossvalidate_temperature_panels import physical,topology
from smooth_reference_outlet_curves import source_centres,resample,SPECS
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv,qp_admm
from review_temperature_wall_and_shock import shock_points
BASE=R/'results/temperature_local_review'
OUT=R/'results/temperature_transition_review'
FIG=R/'figures_new/short_completion'

def smooth_end(p,image,g,boxes,length=45.,endpoint=None,edge_start=None,boundary=None,head_direction=None):
    """Single local cubic spline with fixed body-side C2 join and free end slope."""
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    last=int(np.searchsorted(arc,length));last=min(last,len(p)-4)
    seed=p[:last+1];t,q=resample(seed,.5);L=t[-1]
    targets,w,kind=source_centres(q,t,image<128,boxes,g)
    # The native shock and thick wall junction are not centre measurements.
    w[w<.9]=0
    edge=[]
    if edge_start is not None:
        # Source band outer edge plus half of an adjacent clear stroke width.
        # This is an edge-guided estimate, explicitly distinct from a centre.
        dq=np.gradient(q,t,axis=0);dq/=np.linalg.norm(dq,axis=1)[:,None]
        for j in range(len(q)):
            if t[j]<edge_start or w[j]>.9:continue
            xy=physical(q[j:j+1],g)[0];radial=np.array([(xy[0]-1)/g['x_pixels_per_radius'], -xy[1]/g['y_pixels_per_radius']])
            normal=np.array([-dq[j,1],dq[j,0]])
            if np.dot(normal,radial)<0:normal=-normal
            offsets=np.arange(-9,9.01,.25);probes=np.rint(q[j]+offsets[:,None]*normal).astype(int)
            ink=image[probes[:,1],probes[:,0]]<128;ids=np.flatnonzero(ink)
            runs=[a for a in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(a)]
            if not runs:continue
            band=min(runs,key=lambda a:np.min(abs(offsets[a])))
            width=len(band)*.25
            if width<3 or width>12 or abs(np.mean(offsets[band]))>4:continue
            shift=offsets[band[-1]]-1.5
            if abs(shift)>3.5:continue
            targets[j]=q[j]+normal*shift;w[j]=.45;kind[j]='visible_outer_edge_estimate'
            edge.append(j)
    nodes=np.arange(12.,L-5,12.)
    turn=float(t[np.argmin(q[:,0])])
    if 4<turn<L-4:
        nodes=np.unique(np.r_[nodes,np.arange(max(3,turn-7),min(L-3,turn+7),3.)])
    k=np.r_[np.repeat(0.,4),nodes,np.repeat(L,4)]
    B=basis(t,k);n=B.shape[1]
    grid=np.linspace(.001,L-.001,350);D=deriv(grid,k,order=2)*np.sqrt(L/len(grid))
    eps=1e-6;be=basis(np.array([L]),k)[0];b0=basis(np.array([0.]),k)[0]
    de=deriv(np.array([L-eps]),k,order=1)[0];dde=deriv(np.array([L-eps]),k,order=2)[0]
    # Estimate the existing source tangent/curvature from the unchanged body.
    more=p[max(0,last-6):min(len(p),last+9)]
    ss=arc[max(0,last-6):min(len(p),last+9)]-arc[last]
    co0=np.polynomial.polynomial.polyfit(ss,more,3)
    C=[be,de,dde];values=[p[last],co0[1],2*co0[2]]
    if endpoint is not None:C.append(b0);values.append(endpoint)
    # Natural open end curvature; no prescribed horizontal end tangent.
    C.append(deriv(np.array([eps]),k,order=2)[0]);values.append([0,0])
    C=np.array(C);values=np.array(values);candidates=[];attempts=[]
    for penalty in [1.,5.,20.,80.,320.,1280.]:
        A=B*w[:,None];rhs=targets*w[:,None]
        H=A.T@A+penalty*D.T@D+np.eye(n)*1e-10
        if boundary is None:
            K=np.block([[H,C.T],[C,np.zeros((len(C),len(C)))]])
            co=np.linalg.lstsq(K,np.vstack([A.T@rhs,values]),rcond=None)[0][:n]
            equality_error=float(np.max(abs(C@co-values)))
        else:
            # Constrain the source boundary, not its inherited intersection
            # height. Its remaining scalar position is determined by ink.
            CC=np.zeros((len(C)*2+1,n*2));vv=[]
            for axis in range(2):
                CC[axis*len(C):(axis+1)*len(C),axis*n:(axis+1)*n]=C
                vv.extend(values[:,axis])
            CC[-1,:n]=b0;CC[-1,n:]=-boundary[0]*b0;vv.append(boundary[1])
            HH=np.block([[H,np.zeros_like(H)],[np.zeros_like(H),H]])
            K=np.block([[HH,CC.T],[CC,np.zeros((len(CC),len(CC)))]])
            ff=np.r_[A.T@rhs[:,0],A.T@rhs[:,1]]
            if head_direction is None:
                answer=np.linalg.lstsq(K,np.r_[ff,vv],rcond=None)[0][:2*n]
            else:
                # Suppress sub-pixel terminal raster wiggles only when a broad
                # independently read source window fixes the trend direction.
                # No end slope or horizontal segment is prescribed.
                dg=deriv(np.linspace(1e-6,L-8,100),k,order=1)
                G=np.c_[head_direction*g['flow_axis_slope']*dg,-head_direction*dg]
                answer,_=qp_admm(HH,ff,G,np.zeros(len(G)),CC,np.array(vv))
            co=np.c_[answer[:n],answer[n:]]
            equality_error=float(np.max(abs(CC@answer-np.array(vv))))
        err=np.linalg.norm(B@co-targets,axis=1)
        strong=w>.9
        attempts.append(dict(penalty=penalty,max_source=float(err[strong].max()) if strong.any() else None,
            p95=float(np.quantile(err[strong],.95)) if strong.any() else None))
        if not strong.any() or err[strong].max()>1.8 or np.quantile(err[strong],.95)>1.3:continue
        if edge and err[edge].max()>2.0:continue
        tt=np.linspace(0,L,int(L*5)+1);curve=basis(tt,k)@co
        # No reversal into the solid wall or back toward the shock.
        tang=deriv(tt[1:-1],k,order=1)@co
        direction=(q[-1]-q[0]);direction/=np.linalg.norm(direction)
        attempts[-1]['min_forward']=float(np.min(tang@direction))
        signs=np.sign(tang[:,0][abs(tang[:,0])>.03])
        turns=int(np.sum(signs[1:]!=signs[:-1]))
        if 4<turn<L-4:
            if turns!=1 or np.min(np.linalg.norm(tang,axis=1))<.1:continue
        elif np.min(tang@direction)<.03:continue
        candidates.append((curve,dict(source_knots=k.tolist(),source_controls=co.tolist(),
            source_length=L,penalty=penalty,source_centre_max_pixels=float(err[strong].max()),
            source_centre_rms_pixels=float(np.sqrt(np.mean(err[strong]**2))),source_centre_points=int(strong.sum()),
            edge_estimate_points=len(edge),edge_estimate_max_pixels=float(err[edge].max()) if edge else None,
            native_observations=targets.tolist(),observation_weights=w.tolist(),observation_kinds=kind.tolist(),
            end_slope_prescribed=False,body_join_C2_error=equality_error,source_boundary=boundary,
            source_window_direction_constraint=head_direction,
            min_forward_derivative=float(np.min(tang@direction)),x_direction_changes=turns,unchanged_body_start=last)))
    if not candidates:raise RuntimeError(('No source-supported end fit',p[0].tolist(),L,int((w>.9).sum()),attempts))
    curve,check=candidates[-1]
    return np.vstack([curve[:-1],p[last:]]),check

def export(meta,sets,repairs):
    common={}
    for name,paths in sets.items():
        panel=meta['panels'][name];g=panel['independent_geometry_registration']
        check=topology(paths,g);assert check['passed'],(name,check)
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        panel.update(native_source_file=str(file.relative_to(R)),source_vectors_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),topology=check)
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,g)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R'])
        for name,paths in sets.items():
            panel=meta['panels'][name]
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,panel['independent_geometry_registration'])
                w.writerows([name,key,e['level'],e['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(p,xy)))
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',transition_repairs=repairs,
        parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),paper_replaced=False,CFD_field_loaded=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')

def diagnostics(meta,sets):
    source=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    windows=dict(wall=((153,240,430,500),(140,226,780,848)),
        shock=((50,164,295,402),(50,164,878,985)),
        outlet=((273,363,370,417),(260,348,862,910)))
    for area,rois in windows.items():
        fig,axs=plt.subplots(2,3,figsize=(12,6.8),constrained_layout=True)
        for row,name in enumerate(['Kopriva','Zhong']):
            x0,x1,y0,y1=rois[row]
            oldmeta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
            old=np.load(R/oldmeta['panels'][name]['native_source_file'])
            for col in range(3):
                ax=axs[row,col];ax.imshow(source,cmap='gray',interpolation='nearest')
                if col:
                    paths=old if col==1 else sets[name]
                    for key in paths:
                        p=paths[key];y=1280-p[:,1] if name=='Kopriva' else p[:,1]
                        ax.plot(p[:,0],y,color='#e99825' if col==1 else '#139ce4',lw=.75)
                ax.set(xlim=(x0,x1),ylim=(y1,y0),title=name+': '+['Original','Previous','Revised'][col]);ax.set_aspect('equal')
        fig.savefig(FIG/f'temperature_{area}_retained_source_review.png',dpi=220);plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'));sets={};repairs=[]
    pretrim=json.loads((R/'results/temperature_outlet_source_review/crossvalidation.json').read_text(encoding='utf8'))
    for name,panel in meta['panels'].items():
        old=np.load(R/panel['native_source_file']);paths={k:old[k].copy() for k in old.files}
        image=np.array(Image.open(R/SPECS[name]['image']).convert('L'));g=panel['independent_geometry_registration']
        if name=='Kopriva':
            before=np.load(R/pretrim['panels'][name]['native_source_file'])
            for key,reverse,min_y in [('segment_005',False,819.),('segment_006',False,804.),('segment_007',True,794.5)]:
                original=before[key][::-1] if reverse else before[key]
                # Restore the source-visible edge beyond the old width cutoff.
                # At most about 14 native pixels of edge guidance precede a
                # separated centre observation; no extension to a CFD wall.
                if key=='segment_005':
                    start=int(np.argmin(abs(original[:,1]-min_y)))
                    seed=original[start:]
                else:
                    seed=original.copy()
                # Use monotone source-y parameter to avoid following an old
                # skeleton branch backwards into the merged wall outline.
                if key=='segment_007':
                    j=int(np.searchsorted(np.maximum.accumulate(seed[:,1]),800.))
                    seed=np.vstack([[166.6,794.5],seed[j:]])
                new,check=smooth_end(seed,image,g,[],length=48.,endpoint=None,edge_start=0.)
                # Keep the completed shock-side suffix from the previous stage.
                replacement=new[::-1] if reverse else new
                oldpath=paths[key];body=before[key]
                if reverse:
                    match=int(np.argmin(np.linalg.norm(oldpath-body[0],axis=1)))
                    replacement=np.vstack([oldpath[:match],replacement])
                else:
                    match=int(np.argmin(np.linalg.norm(oldpath-body[-1],axis=1)))
                    replacement=np.vstack([replacement,oldpath[match+1:]])
                paths[key]=replacement
                repairs.append(dict(reference=name,component=key,level=panel['branch_assignment'][key]['level'],
                    kind='wall_visible_edge_and_centre_refit',fit=check,CFD_used=False))
                print(name,key,'wall',check['source_centre_max_pixels'],check['edge_estimate_points'],flush=True)
        for key,e in panel['branch_assignment'].items():
            if e['branch']!='shock_facing' or e['level']>7.0 or e['level']<4.5:continue
            p=paths[key];reverse=p[0,0]>p[-1,0];q=p[::-1] if reverse else p
            sp=shock_points(image);loc=sp[abs(sp[:,0]-q[0,1])<25]
            cc=np.polyfit(loc[:,0]-q[0,1],loc[:,1],2)
            boundary=[float(cc[1]),float(cc[2]-cc[1]*q[0,1])]
            new,check=smooth_end(q,image,g,SPECS[name]['boxes'],length=42.,boundary=boundary)
            paths[key]=new[::-1] if reverse else new
            repairs.append(dict(reference=name,component=key,level=e['level'],kind='shock_single_spline_transition',fit=check,CFD_used=False))
        for key,e in panel['branch_assignment'].items():
            if not (e['level'] in [5.25,5.] and e['branch']=='shock_facing' or e['branch']=='inner_return'):continue
            p=paths[key];reverse=p[0,1]>p[-1,1];q=p[::-1] if reverse else p
            # Start from the smaller-y outlet head, not the downstream side of
            # the same U. Both remain physically separate branches.
            end=q[0];v=end-q[min(12,len(q)-1)];v/=np.linalg.norm(v)
            distance=(g['outlet_shear']*end[1]+g['outlet_intercept']-end[0])/(v[0]-g['outlet_shear']*v[1])
            if distance>.1:
                assert distance<10
                q=np.vstack([end+v*distance,q])
            boundary=[g['outlet_shear'],g['outlet_intercept']]
            ar=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
            stop=int(np.searchsorted(ar,30.));st,seed=resample(q[:stop+1],.5)
            _,weights,_=source_centres(seed,st,image<128,SPECS[name]['boxes'],g)
            if (weights>.9).sum()<8:
                repairs.append(dict(reference=name,component=key,level=e['level'],
                    kind='outlet_reviewed_existing_trace_retained',
                    reason='Too few separately resolvable native centres for a new open-end fit; retain the prior source-edge reconstruction.',CFD_used=False))
                print(name,key,'outlet retained: insufficient separate centres',flush=True)
                continue
            guide=None
            if name=='Kopriva' and e['level']==5.:
                original_review=json.loads((R/'results/temperature_outlet_source_review/crossvalidation.json').read_text(encoding='utf8'))
                prior=next(r for r in original_review['panels'][name]['native_head_review_repairs'] if r['level']==5.)
                guide=prior['fit']['source_direction_sign']
            new,check=smooth_end(q,image,g,SPECS[name]['boxes'],length=60.,boundary=boundary,head_direction=guide)
            paths[key]=new[::-1] if reverse else new
            repairs.append(dict(reference=name,component=key,level=e['level'],kind='outlet_free_intersection_transition',fit=check,CFD_used=False))
            print(name,key,'outlet',check['source_centre_max_pixels'],flush=True)
        sets[name]=paths
    export(meta,sets,repairs);diagnostics(meta,sets)
    print('Source-supported transition review exported.',flush=True)

if __name__=='__main__':main()
