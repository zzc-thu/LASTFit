"""Refit three blue outlet curves without flat tails or inherited end slopes.

Contract: one source-driven cubic spline per local U branch; a soft source
constraint on outlet height and free slope, fixed source frame, natural
curvature boundary. No separate terminal
plateau is attached. Green curves and the calculated field are not fitted.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as h
from smooth_reference_outlet_curves import resample,source_centres,end_derivatives
from crossvalidate_temperature_panels import physical,topology
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

BASE=R/'results/temperature_outlet_c2'
PREVIOUS=R/'results/temperature_outlet_direction'
OUT=R/'results/temperature_outlet_natural'

def free_outlet_fit(p,t,target,weights,turn,g,raw_columns):
    L=t[-1]
    nodes=sorted(set(np.r_[np.arange(12.,L-5,12.),np.arange(max(3.,turn-15),min(L-3,turn+15),3.)].tolist()))
    knots=np.r_[np.repeat(0.,4),nodes,np.repeat(L,4)];B=h.basis(t,knots);n=B.shape[1]
    eps=.005;grid=np.linspace(.01,L-.01,max(40,int(L*2)))
    D=(h.basis(grid+eps,knots)-2*h.basis(grid,knots)+h.basis(grid-eps,knots))/eps**2*np.sqrt(L/len(grid))
    b0=h.basis(np.array([0.]),knots)[0];bn=h.basis(np.array([L]),knots)[0]
    bs=h.basis(np.array([eps]),knots)[0];bss=h.basis(np.array([2*eps]),knots)[0]
    be=h.basis(np.array([L-eps]),knots)[0];bee=h.basis(np.array([L-2*eps]),knots)[0]
    d0=(bs-b0)/eps;dd0=(bss-2*bs+b0)/eps**2;ddn=(bn-2*be+bee)/eps**2
    v0,_,k0,_=end_derivatives(p,t)
    C=[];values=[]
    # Keep the body-side join. The outlet endpoint/tangent are not inherited.
    for b,value in [(b0,p[0]),(d0,v0),(dd0,k0)]:
        for axis in [0,1]:
            row=np.zeros(n*2);row[axis*n:(axis+1)*n]=b;C.append(row);values.append(value[axis])
    row=np.r_[bn,-g['outlet_shear']*bn];C.append(row);values.append(g['outlet_intercept'])
    for axis in [0,1]:
        row=np.zeros(n*2);row[axis*n:(axis+1)*n]=ddn;C.append(row);values.append(0.)
    C=np.array(C);values=np.array(values)
    first=int(np.argmin(p[:,0]));column_t=np.interp(raw_columns[:,0],p[first:,0],t[first:])
    column_B=h.basis(column_t,knots)
    A=np.vstack([B*weights[:,None],column_B*1.5])
    obs=np.vstack([target*weights[:,None],raw_columns*1.5])
    # The frame obscures the final few pixels. A soft height estimate from the
    # last visible native centres prevents unconstrained extrapolation toward
    # the edge of a thick stroke. This is not a slope or horizontal constraint.
    end_height_estimate=float(np.median(raw_columns[-5:,1]));end_height_weight=2.
    candidates=[];diagnostics=[]
    for penalty in [.2,1,5,20,80,320,1280,5120]:
        H=A.T@A+penalty*(D.T@D)+np.eye(n)*1e-10
        Hy=H+end_height_weight**2*np.outer(bn,bn)
        HH=np.block([[H,np.zeros_like(H)],[np.zeros_like(H),Hy]])
        K=np.block([[HH,C.T],[C,np.zeros((len(C),len(C)))]])
        rhs=np.r_[A.T@obs[:,0],A.T@obs[:,1]+end_height_weight**2*bn*end_height_estimate,values]
        sol=np.linalg.lstsq(K,rhs,rcond=None)[0][:n*2];co=np.c_[sol[:n],sol[n:]]
        predicted=B@co;error=np.linalg.norm(predicted-target,axis=1);trusted=weights>.9
        tt=np.linspace(0,L,int(L*4)+1);curve=h.basis(tt,knots)@co
        dx=np.gradient(curve[:,0],tt);sign=np.sign(dx[abs(dx)>.03]);turns=int(np.sum(sign[1:]!=sign[:-1]))
        column_error=np.linalg.norm(column_B@co-raw_columns,axis=1)
        diagnostics.append(dict(penalty=penalty,error=float(error[trusted].max()),p95=float(np.quantile(error[trusted],.95)),turns=turns,
            column_error=float(column_error.max()),
            frame_excess=float(np.max(curve[tt>=turn,0]-g['outlet_shear']*curve[tt>=turn,1]-g['outlet_intercept']))))
        if error[trusted].max()>1.8 or np.quantile(error[trusted],.95)>1.15 or turns!=1:continue
        # The source frame is a boundary, never a tracing target line.
        if column_error.max()>1.25:continue
        if abs(curve[-1,1]-end_height_estimate)>.6:continue
        if np.any(curve[tt>=turn,0]-g['outlet_shear']*curve[tt>=turn,1]-g['outlet_intercept']>.02):continue
        last=curve[-1]-curve[-5]
        endpoint_native_slope=float(last[1]/last[0])
        endpoint_physical_slope=float((g['flow_axis_slope']-endpoint_native_slope)*g['x_pixels_per_radius']/g['y_pixels_per_radius']/(1-g['outlet_shear']*endpoint_native_slope))
        candidates.append((penalty,tt,curve,dict(source_max_pixels=float(error[trusted].max()),
            source_rms_pixels=float(np.sqrt(np.mean(error[trusted]**2))),source_p95_pixels=float(np.quantile(error[trusted],.95)),
            one_U_turn=True,spline_knots=knots.tolist(),spline_control_points=co.tolist(),
            penalty=penalty,endpoint_native_slope=endpoint_native_slope,endpoint_physical_slope=endpoint_physical_slope,
            direct_native_columns=raw_columns.tolist(),direct_native_column_max_pixels=float(column_error.max()),
            soft_source_endpoint_height=end_height_estimate,endpoint_height_source_weight=end_height_weight,
            equality_max=float(np.max(abs(C@sol-values))),outlet_height_fixed=False,outlet_slope_fixed=False,
            horizontal_piece_attached=False,natural_endpoint_curvature=True)))
    if not candidates:raise RuntimeError(('No free-outlet source fit met geometric/source checks',diagnostics))
    return candidates[-1]

def native_column_centres(image,p,g,start):
    j=int(np.argmin(p[:,0]));head=p[j:];last=int(np.floor(g['outlet_shear']*p[-1,1]+g['outlet_intercept']-2.1));result=[]
    for x in range(start,last+1):
        y=float(np.interp(x,head[:,0],head[:,1]));ids=np.flatnonzero(image[:,x]<128)
        runs=np.split(ids,np.flatnonzero(np.diff(ids)>1)+1);candidates=[]
        for q in runs:
            if 2<=len(q)<=6 and abs(float(q.mean())-y)<2.2:candidates.append((abs(float(q.mean())-y),float(q.mean())))
        candidates.sort()
        if candidates and (len(candidates)==1 or candidates[1][0]-candidates[0][0]>1):result.append([float(x),candidates[0][1]])
    return np.array(result)

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    image=np.array(Image.open(R/'results/temperature_kopriva_upper/upper_source_reflected.png').convert('L'));ink=image<128
    panel=meta['panels']['Kopriva'];g=panel['independent_geometry_registration']
    original=np.load(R/panel['native_source_file']);blue={key:original[key].copy() for key in original.files};repairs=[];observations=[]
    for parent in panel['outlet_c2_repairs']:
        if parent['level'] not in [5.,4.75,4.5]:continue
        key=parent['component'];before=blue[key];reverse=before[0,1]<before[-1,1];q=before[::-1] if reverse else before
        anchor=np.array(parent['modified_source_interval'][0]);start=int(np.argmin(np.linalg.norm(q-anchor,axis=1)))
        t,p=resample(q[start:]);turn=float(t[np.argmin(p[:,0])])
        targets,weights,kinds=source_centres(p,t,ink,[],g)
        # Unresolved ink and frame positions are not measurements. The former
        # interpolated endpoint has no positional or tangent weight here.
        weights[weights<.9]=0.
        columns=native_column_centres(image,p,g,300 if parent['level']==5. else 320 if parent['level']==4.75 else 338)
        penalty,tt,curve,fit=free_outlet_fit(p,t,targets,weights,turn,g,columns)
        blend=np.minimum(tt/10.,1.);blend=blend**3*(10-15*blend+6*blend**2)
        old=np.c_[np.interp(tt,t,p[:,0]),np.interp(tt,t,p[:,1])]
        curve=old*(1-blend[:,None])+curve*blend[:,None]
        at_obs=np.c_[np.interp(t,tt,curve[:,0]),np.interp(t,tt,curve[:,1])]
        err=np.linalg.norm(at_obs-targets,axis=1)[weights>.9];assert err.max()<1.8
        revised=np.vstack([q[:start],curve]);blue[key]=revised[::-1] if reverse else revised
        repairs.append(dict(component=key,level=parent['level'],source_prefix_unchanged_points=start,
            modified_source_interval=[q[start].tolist(),curve[-1].tolist()],fit=fit,
            final_source_max_pixels=float(err.max()),final_source_rms_pixels=float(np.sqrt(np.mean(err**2))),
            source_samples=int((weights>.9).sum()),old_endpoint_not_used=True,CFD_used=False))
        for j,(seed,target,w,kind) in enumerate(zip(p,targets,weights,kinds)):
            observations.append([key,parent['level'],j,*seed,*target,w,kind])
        print(parent['level'],'native end slope',fit['endpoint_native_slope'],'source max',err.max(),'penalty',penalty)
    records={};common={};sets={}
    for name,panel in meta['panels'].items():
        native=np.load(R/panel['native_source_file']);paths=blue if name=='Kopriva' else {k:native[k].copy() for k in native.files}
        check=topology(paths,panel['independent_geometry_registration']);assert check['passed'],check
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        rec=dict(panel);rec.update(native_source_file=str(file.relative_to(R)),topology=check,
            source_vectors_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),parent_source_vectors_sha256=hashlib.sha256((R/panel['native_source_file']).read_bytes()).hexdigest())
        if name=='Kopriva':
            rec['free_outlet_repairs']=repairs
            changed={p['component'] for p in repairs}
            for parent in rec['outlet_c2_repairs']:
                if parent['component'] in changed:
                    parent['superseded_by_free_outlet_fit']=True
                    parent['current_model_representation']='Use the free_outlet_repairs spline model for this local suffix. The former clamped endpoint model and the later horizontal-piece patch are not used.'
        records[name]=rec;sets[name]=paths
        for key,p in paths.items():
            entry=panel['branch_assignment'][key];common[f"{name}_T{entry['level']:.2f}_{entry['branch']}"]=physical(p,panel['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_pixel_x','native_pixel_y','x_minus_xn_over_R','y_over_R'])
        for name,paths in sets.items():
            for key,p in paths.items():
                entry=records[name]['branch_assignment'][key];xy=physical(p,records[name]['independent_geometry_registration'])
                w.writerows([name,key,entry['level'],entry['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(p,xy)))
    with (OUT/'native_source_observations.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['component','level','sample','seed_x','seed_y','observed_centre_x','observed_centre_y','weight','kind']);w.writerows(observations)
    record=dict(meta,panels=records,status='PASS_DIGITISATION_CROSSCHECK',
        horizontal_tail_constraints_removed=True,free_source_outlet_slope=True,outlet_height_source_regularized=True,
        exact_outlet_height_constraint=False,
        computed_field_loaded=False,paper_replaced=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    previous=json.loads((PREVIOUS/'crossvalidation.json').read_text(encoding='utf8'));old=np.load(R/previous['panels']['Kopriva']['native_source_file'])
    fig,axs=plt.subplots(3,2,figsize=(10,7),constrained_layout=True)
    for row,rep in enumerate(repairs):
        key=rep['component'];p=blue[key];q=p[::-1] if p[0,1]<p[-1,1] else p
        # Show the local U, not the shock-facing arc of the same temperature.
        local=q[rep['source_prefix_unchanged_points']:]
        idx=int(np.argmin(local[:,0]));x0=local[idx,0]-3;ylo=local[idx:,1].min()-5;yhi=local[idx:,1].max()+5
        for col in [0,1]:
            ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
            a=old[key];ax.plot(a[:,0],a[:,1],color='#f1a53d',ls='--',lw=.8,label='Previous imposed flat tail')
            if col:ax.plot(p[:,0],p[:,1],color='#00bade',lw=.9,label='Single source-driven curve')
            ax.set_xlim(x0,360);ax.set_ylim(yhi,ylo);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(f"T/Tinf={rep['level']:.2f}: "+('previous' if not col else 'free outlet'),fontsize=10)
    handles,labels=axs[0,1].get_legend_handles_labels()
    fig.legend(handles,labels,fontsize=9,loc='upper center',bbox_to_anchor=(.5,1.03),ncol=2,frameon=False)
    fig.savefig(R/'figures_new/short_completion/temperature_blue_natural_source_check.png',dpi=230,bbox_inches='tight',pad_inches=.1);plt.close(fig)

if __name__=='__main__':main()
