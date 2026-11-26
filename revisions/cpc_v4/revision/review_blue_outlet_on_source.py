"""Native-pixel outlet review and source-driven, shape-constrained correction.

Contract: inspect each blue contour directly on the ORIGINAL upper-panel image.
No numerical comparison field is loaded. Preserve clear source positions, the
dominant source trend, C2 continuity and progressively easing terminal curvature.
Do not attach horizontal segments or force any endpoint tangent to zero.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as h
from crossvalidate_temperature_panels import physical,topology
from smooth_reference_outlet_curves import resample,source_centres
from refit_reference_outlet_naturally import native_column_centres
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

BASE=R/'results/temperature_outlet_natural'
OUT=R/'results/temperature_outlet_source_review'

def basis_degree(t,k,p):
    b=((t[:,None]>=k[:-1])&(t[:,None]<k[1:])).astype(float)
    for d in range(1,p+1):
        q=np.zeros((len(t),len(k)-d-1))
        for j in range(q.shape[1]):
            a=k[j+d]-k[j];c=k[j+d+1]-k[j+1]
            if a>0:q[:,j]+=(t-k[j])/a*b[:,j]
            if c>0:q[:,j]+=(k[j+d+1]-t)/c*b[:,j+1]
        b=q
    return b

def deriv(t,k,p=3,order=1):
    if not order:return basis_degree(t,k,p)
    b=deriv(t,k,p-1,order-1);q=np.zeros((len(t),len(k)-p-1))
    for j in range(q.shape[1]):
        a=k[j+p]-k[j];c=k[j+p+1]-k[j+1]
        if a>0:q[:,j]+=p/a*b[:,j]
        if c>0:q[:,j]-=p/c*b[:,j+1]
    return q

def qp_admm(H,f,G,b,E,value):
    """Small convex least-squares QP with linear inequalities Gx >= b."""
    norms=np.linalg.norm(G,axis=1);good=norms>1e-12
    G=G[good]/norms[good,None];b=b[good]/norms[good]
    rho=20.;n=len(f)
    K=np.block([[H+rho*G.T@G,E.T],[E,np.zeros((len(E),len(E)))]])
    inv=np.linalg.inv(K)
    x=(inv@np.r_[f,value])[:n];z=np.maximum(G@x,b);dual=np.zeros(len(b))
    for iteration in range(24000):
        x=(inv@np.r_[f+rho*G.T@(z-dual),value])[:n]
        gx=G@x;old=z;z=np.maximum(gx+dual,b);dual+=gx-z
        if iteration%25==0:
            primal=float(np.max(abs(gx-z)));res=float(np.max(abs(rho*G.T@(z-old))))
            if primal<2e-7 and res<2e-6:break
    violation=float(np.min(G@x-b))
    if violation< -3e-6:raise RuntimeError(('shape QP did not converge',violation,iteration))
    return x,dict(iterations=iteration,scaled_inequality_margin=violation,equality_error=float(np.max(abs(E@x-value))))

def refit_head(parent,seed_p,seed_t,image,g,level):
    k=np.array(parent['fit']['spline_knots']);oldco=np.array(parent['fit']['spline_control_points'])
    eps=1e-6;L=k[-1];dense=np.linspace(eps,L-eps,1800)
    B=h.basis(dense,k);oldcurve=B@oldco;turn=int(np.argmin(oldcurve[:,0]));turn_t=dense[turn]
    # Fixed desheared streamwise coordinate from the existing SOURCE trace.
    # Refit only the normal coordinate; the source frame then stays exact.
    m=g['outlet_shear'];a=g['flow_axis_slope'];b0=g['outlet_intercept']
    uco=oldco[:,0]-m*oldco[:,1]-b0
    zco=oldco[:,1]-a*(oldco[:,0]-50)
    active=np.flatnonzero(k[:len(zco)]>=turn_t+1.)
    assert len(active)>=3
    fixed=np.setdiff1d(np.arange(len(zco)),active)
    support_start=float(k[active[0]])
    centres,weights,kinds=source_centres(seed_p,seed_t,image<128,[],g);weights[weights<.9]=0.
    columns=native_column_centres(image,seed_p,g,300 if level==5 else 320 if level==4.75 else 338)
    j=int(np.argmin(seed_p[:,0]));ct=np.interp(columns[:,0],seed_p[j:,0],seed_t[j:])
    source_z=columns[:,1]-a*(columns[:,0]-50)
    dominant=float(np.polyfit(columns[:,0],source_z,1)[0]);sign=1. if dominant>=0 else -1.
    obs_t=np.r_[seed_t,ct];obs=np.r_[centres[:,1]-a*(centres[:,0]-50),source_z]
    w=np.r_[weights,np.full(len(ct),1.8)]
    basis=h.basis(obs_t,k);target=obs-basis[:,fixed]@zco[fixed]
    A=basis[:,active]*w[:,None];rhs=target*w
    head_start=max(support_start+1.,turn_t+13.)
    gt=np.linspace(head_start,L-eps,160)
    D1=deriv(gt,k,order=1);D2=deriv(gt,k,order=2)
    up=D1@uco;upp=D2@uco;assert np.min(up)>.15
    # sign*dZ/dU >= 0 and sign*d²Z/dU² <= 0. The magnitude
    # of the tail slope can ease naturally without being set to zero.
    Gfull=np.vstack([sign*D1,-sign*(up[:,None]*D2-upp[:,None]*D1)])
    G=Gfull[:,active];bounds=-Gfull[:,fixed]@zco[fixed]
    grid=np.linspace(support_start+.01,L-.01,300);D=deriv(grid,k,order=2)*np.sqrt((L-support_start)/300)
    Ea=deriv(np.array([L-eps]),k,order=2)
    E=Ea[:,active];eq=-Ea[:,fixed]@zco[fixed]
    last_z=float(np.median(source_z[-5:]));bn=h.basis(np.array([L]),k)[0]
    candidates=[]
    for penalty in [1.,10.,100.]:
        Da=D[:,active];Df=D[:,fixed]@zco[fixed]
        H=A.T@A+penalty*Da.T@Da+4*np.outer(bn[active],bn[active])+np.eye(len(active))*1e-9
        f=A.T@rhs-penalty*Da.T@Df+4*bn[active]*(last_z-bn[fixed]@zco[fixed])
        solution,check=qp_admm(H,f,G,bounds,E,eq)
        zz=zco.copy();zz[active]=solution
        def native(t):
            basis=h.basis(t,k);u=basis@uco;z=basis@zz
            x=(u+b0+m*(z-50*a))/(1-m*a);y=z+a*(x-50)
            return np.c_[x,y]
        observed=native(seed_t);error=np.linalg.norm(observed-centres,axis=1)[weights>.9]
        col_error=np.linalg.norm(native(ct)-columns,axis=1)
        if error.max()>1.8 or col_error.max()>1.3:continue
        out_t=np.linspace(support_start,L,int((L-support_start)*5)+1);curve=native(out_t)
        start_point=(h.basis(np.array([support_start]),k)@oldco)[0]
        up2=D1@uco;zp=D1@zz;zpp=D2@zz
        slope=zp/up2;curvature=(zpp*up2-zp*upp)/up2**3
        check.update(dominant_native_source_slope=dominant,source_direction_sign=sign,
            native_column_centres=columns.tolist(),shape_constraint_start_t=head_start,
            min_signed_source_direction=float(np.min(sign*slope)),
            max_signed_slope_curvature=float(np.max(sign*curvature)),
            source_centre_max_pixels=float(error.max()),source_centre_rms_pixels=float(np.sqrt(np.mean(error**2))),
            source_column_max_pixels=float(col_error.max()),slope_not_prescribed=True,
            no_horizontal_segment=True,penalty=penalty,support_start_t=support_start,
            active_control_indices=active.tolist(),source_knots=k.tolist(),source_u_controls=uco.tolist(),source_z_controls=zz.tolist(),
            source_fit_parameters=seed_t.tolist(),native_source_centres=centres.tolist(),source_weights=weights.tolist())
        candidates.append((curve,out_t,start_point,check))
    if not candidates:raise RuntimeError(('No shape-constrained source fit met positional tolerances',level,dominant))
    return candidates[-1]

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    panel=meta['panels']['Kopriva'];g=panel['independent_geometry_registration']
    image_path=R/'inputs/reference_comparison/zhong1998_figure16.png'
    native_image=np.array(Image.open(image_path).convert('L'))
    reflected=np.array(Image.open(R/'results/temperature_kopriva_upper/upper_source_reflected.png').convert('L'))
    original=np.load(R/panel['native_source_file']);blue={k:original[k].copy() for k in original.files};repairs=[]
    # The seed sampling comes from the immutable pre-graft source trace.
    seed_meta=json.loads((R/'results/temperature_outlet_c2/crossvalidation.json').read_text(encoding='utf8'))
    seed=np.load(R/seed_meta['panels']['Kopriva']['native_source_file'])
    for parent in panel['free_outlet_repairs']:
        key=parent['component'];q0=seed[key];q0=q0[::-1] if q0[0,1]<q0[-1,1] else q0
        start=parent['source_prefix_unchanged_points'];t,p=resample(q0[start:])
        # Its knots were built from this same seed sampling and arc length.
        assert abs(t[-1]-parent['fit']['spline_knots'][-1])<1e-5
        curve,tt,startpoint,check=refit_head(parent,p,t,reflected,g,parent['level'])
        before=blue[key];reverse=before[0,1]<before[-1,1];q=before[::-1] if reverse else before
        i=int(np.argmin(np.linalg.norm(q-startpoint,axis=1)))
        assert np.linalg.norm(q[i]-startpoint)<.4
        revised=np.vstack([q[:i],curve]);blue[key]=revised[::-1] if reverse else revised
        repairs.append(dict(component=key,level=parent['level'],unchanged_prefix_points=i,
            corrected_native_interval=[curve[0].tolist(),curve[-1].tolist()],fit=check,
            method='Source-only cubic spline with dominant-trend and easing-curvature inequalities; no horizontal segment or prescribed outlet tangent.',CFD_used=False))
        print(parent['level'],'source slope',check['dominant_native_source_slope'],'max centre',check['source_centre_max_pixels'],
              'column error',check['source_column_max_pixels'],'QP',check['iterations'])
    records={};common={};sets={}
    for name,pan in meta['panels'].items():
        z=np.load(R/pan['native_source_file']);paths=blue if name=='Kopriva' else {k:z[k].copy() for k in z.files}
        geom=pan['independent_geometry_registration'];check=topology(paths,geom);assert check['passed'],check
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        record=dict(pan);record.update(native_source_file=str(file.relative_to(R)),source_vectors_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
            parent_source_vectors_sha256=hashlib.sha256((R/pan['native_source_file']).read_bytes()).hexdigest(),topology=check)
        if name=='Kopriva':record['native_head_review_repairs']=repairs
        records[name]=record;sets[name]=paths
        for key,p in paths.items():
            entry=pan['branch_assignment'][key];common[f"{name}_T{entry['level']:.2f}_{entry['branch']}"]=physical(p,geom)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_reflected_y','x_over_R','y_over_R'])
        for name,paths in sets.items():
            for key,p in paths.items():
                entry=records[name]['branch_assignment'][key];xy=physical(p,records[name]['independent_geometry_registration'])
                w.writerows([name,key,entry['level'],entry['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(p,xy)))
    record=dict(meta,panels=records,status='PASS_DIGITISATION_CROSSCHECK',
        original_pixel_panels_reviewed_individually=True,head_shape_constraints=True,
        no_horizontal_grafts=True,no_CFD_target_in_fit=True,paper_replaced=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    # All panels below use ORIGINAL pixel orientation, unwarped and uncropped
    # in the source file. Bounds are identical within each diagnostic row.
    rois={5.25:(244,362,850,901),5.:(273,362,872,908),4.75:(301,362,881,919),4.5:(329,362,887,933)}
    fig,axs=plt.subplots(4,2,figsize=(10,9),constrained_layout=True)
    for row,level in enumerate([5.25,5.,4.75,4.5]):
        key=next(k for k,e in panel['branch_assignment'].items() if e['level']==level and(e['branch']=='inner_return' if level<5 else e['branch']=='shock_facing'))
        x0,x1,yr0,yr1=rois[level];y0,y1=1280-yr1,1280-yr0
        for col in [0,1]:
            ax=axs[row,col];ax.imshow(native_image,cmap='gray',interpolation='nearest')
            if col:
                p=blue[key];ax.plot(p[:,0],1280-p[:,1],color='#1597e5',lw=.8)
            ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(f'T/Tinf={level:.2f}: '+('original pixels' if not col else 'reviewed tracing'),fontsize=10)
        single,sax=plt.subplots(1,3,figsize=(10,3.2),constrained_layout=True)
        for col in range(3):
            ax=sax[col];ax.imshow(native_image,cmap='gray',interpolation='nearest')
            if col:
                p=original[key] if col==1 else blue[key];ax.plot(p[:,0],1280-p[:,1],color='#f29935' if col==1 else '#1597e5',lw=.85)
            ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(['Original pixels','Previous tracing','Corrected tracing'][col],fontsize=10)
        single.savefig(R/'figures_new/short_completion'/f'blue_outlet_native_T{level:.2f}_review.png',dpi=240);plt.close(single)
    fig.savefig(R/'figures_new/short_completion/blue_outlet_native_individual_review.png',dpi=230);plt.close(fig)

if __name__=='__main__':main()
