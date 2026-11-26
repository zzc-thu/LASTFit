"""Source-only, curvature-regularised outlet reconstruction for both panels.

Contract: retain the separate spectral/fifth-order references and their fixed
geometry maps; replace stitched outlet U segments with single C2 cubic splines.
Use native ink outside text/frame as observations. No CFD field is loaded.
Export candidates, source overlays, per-curve deviation and shape diagnostics.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as h
from crossvalidate_temperature_panels import physical,topology
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

BASE=R/'results/temperature_crossvalidation'
OUT=R/'results/temperature_outlet_c2'
SPECS=dict(Kopriva=dict(image='results/temperature_kopriva_upper/upper_source_reflected.png',
    boxes=[(64,785,106,812),(126,932,165,958),(240,1080,280,1110)]),
    Zhong=dict(image='inputs/reference_comparison/zhong1998_figure16.png',
    boxes=[(305,877,322,892),(330,909,347,931),(243,914,262,941),(277,955,301,986),(321,1000,343,1032)]))

def resample(p,step=.65):
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    keep=np.r_[True,np.diff(s)>1e-8];s=s[keep];p=p[keep]
    t=np.linspace(0,s[-1],max(3,int(s[-1]/step)+1))
    return t,np.c_[np.interp(t,s,p[:,0]),np.interp(t,s,p[:,1])]

def source_centres(p,t,ink,boxes,g):
    delta=np.c_[np.interp(np.minimum(t+2,t[-1]),t,p[:,0])-np.interp(np.maximum(t-2,0),t,p[:,0]),
                np.interp(np.minimum(t+2,t[-1]),t,p[:,1])-np.interp(np.maximum(t-2,0),t,p[:,1])]
    delta/=np.linalg.norm(delta,axis=1)[:,None]
    normals=np.c_[-delta[:,1],delta[:,0]]
    centres=p.copy();weights=np.full(len(p),.10);kind=np.full(len(p),'source_interpolation',dtype='U40')
    offsets=np.arange(-8,8.001,.25)
    for j,(point,normal) in enumerate(zip(p,normals)):
        x,y=point;border=g['outlet_shear']*y+g['outlet_intercept']
        if x>border-3 or any(x0-2<=x<=x1+2 and y0-2<=y<=y1+2 for x0,y0,x1,y1 in boxes):continue
        probes=point+offsets[:,None]*normal
        xx=np.clip(np.round(probes[:,0]).astype(int),0,ink.shape[1]-1)
        yy=np.clip(np.round(probes[:,1]).astype(int),0,ink.shape[0]-1)
        ids=np.flatnonzero(ink[yy,xx]);groups=np.split(ids,np.flatnonzero(np.diff(ids)>1)+1)
        choices=[]
        for q in groups:
            if not len(q):continue
            lo,hi=offsets[q[0]],offsets[q[-1]]
            width=hi-lo+.25;shift=(lo+hi)/2
            if 1.5<=width<=6.5 and abs(shift)<=2.0:
                choices.append((abs(shift),shift))
        choices.sort()
        if choices and (len(choices)==1 or choices[1][0]-choices[0][0]>.8):
            centres[j]=point+choices[0][1]*normal;weights[j]=1.;kind[j]='isolated_native_stroke_centre'
    return centres,weights,kind

def end_derivatives(p,t):
    m=t<=min(10,t[-1]/4);a=np.polynomial.polynomial.polyfit(t[m],p[m],2)
    m=t>=t[-1]-min(10,t[-1]/4);b=np.polynomial.polynomial.polyfit(t[m]-t[-1],p[m],2)
    v0=a[1]/np.linalg.norm(a[1]);v1=b[1]/np.linalg.norm(b[1])
    return v0,v1,2*a[2],np.zeros(2)

def fit_curve(p,t,target,weight,turn):
    length=t[-1]
    internal=sorted(set(np.r_[np.arange(12.,length-5,12.),np.arange(max(3,turn-15),min(length-3,turn+15),3.)].tolist()))
    knots=np.r_[np.repeat(0.,4),internal,np.repeat(length,4)]
    B=h.basis(t,knots)
    grid=np.linspace(.01,length-.01,max(40,int(length*2)))
    eps=.005
    curvature=(h.basis(grid+eps,knots)-2*h.basis(grid,knots)+h.basis(grid-eps,knots))/eps**2
    curvature*=np.sqrt(length/len(grid))
    b0=h.basis(np.array([0.]),knots)[0];bn=h.basis(np.array([length]),knots)[0]
    bs=h.basis(np.array([eps]),knots)[0];bss=h.basis(np.array([2*eps]),knots)[0]
    be=h.basis(np.array([length-eps]),knots)[0];bee=h.basis(np.array([length-2*eps]),knots)[0]
    d0=(bs-b0)/eps;dn=(bn-be)/eps
    dd0=(bss-2*bs+b0)/eps**2;ddn=(bn-2*be+bee)/eps**2
    v0,v1,k0,k1=end_derivatives(p,t)
    C=np.vstack([b0,bn,d0,dn,dd0,ddn])
    values=np.vstack([p[0],p[-1],v0,v1,k0,k1])
    # Exact endpoint position/tangent/curvature constraints, not large weights.
    candidates=[]
    for penalty in [.05,.2,1,5,20,80,320,1280]:
        A=B*weight[:,None];rhs=target*weight[:,None]
        H=A.T@A+penalty*(curvature.T@curvature)+np.eye(B.shape[1])*1e-10
        K=np.block([[H,C.T],[C,np.zeros((len(C),len(C)))]])
        co=np.linalg.lstsq(K,np.vstack([A.T@rhs,values]),rcond=None)[0][:B.shape[1]]
        fitted=B@co;error=np.linalg.norm(fitted-target,axis=1)
        measured=weight>.9
        xx=np.linspace(0,length,int(length*4)+1);curve=h.basis(xx,knots)@co
        # Whole local U segment: one leftmost turn, no small reverse loops.
        dx=np.gradient(curve[:,0],xx);sign=np.sign(dx[abs(dx)>.03]);xturns=int(np.sum(sign[1:]!=sign[:-1]))
        if np.max(error[measured])<1.8 and np.quantile(error[measured],.95)<1.15 and xturns==1:
            candidates.append((penalty,curve,xx,dict(source_centre_max_pixels=float(error[measured].max()),
                source_centre_rms_pixels=float(np.sqrt(np.mean(error[measured]**2))),
                source_centre_p95_pixels=float(np.quantile(error[measured],.95)),x_direction_changes=xturns,
                penalty=penalty,endpoint_constraint_max=float(np.max(abs(C@co-values))),
                spline_knots=knots.tolist(),spline_control_points=co.tolist())))
    if not candidates:raise RuntimeError('No curvature-regularised source fit met the ink/shape tolerances')
    return candidates[-1]

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    records={};rows=[];common={};native_sets={}
    for name,spec in SPECS.items():
        panel=meta['panels'][name];g=panel['independent_geometry_registration']
        source=R/panel['native_source_file'];z=np.load(source);paths={key:z[key].copy() for key in z.files}
        image=np.array(Image.open(R/spec['image']).convert('L'));ink=image<128;repairs=[]
        for key,entry in panel['branch_assignment'].items():
            if not (entry['level'] in [5.25,5.] and entry['branch']=='shock_facing' or entry['branch']=='inner_return'):continue
            original=paths[key];reverse=original[0,1]<original[-1,1]
            q=original[::-1] if reverse else original
            ar=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
            xy=physical(q,g)
            ids=np.flatnonzero((xy[:,0]>.40)&(xy[:,1]>-1.55)&(xy[:,1]<-.9))
            j=int(ids[np.argmin(q[ids,0])]);start=max(0,int(np.searchsorted(ar,max(0,ar[j]-55))))
            t,p=resample(q[start:]);turn=float(ar[j]-ar[start])
            centres,weights,kinds=source_centres(p,t,ink,spec['boxes'],g)
            penalty,new,new_t,check=fit_curve(p,t,centres,weights,turn)
            # A quintic transition suppresses a cut-edge artefact while leaving
            # all coordinates outside the chosen local suffix byte-identical.
            blend=np.minimum(new_t/10.,1.);blend=blend**3*(10-15*blend+6*blend**2)
            old=np.c_[np.interp(new_t,t,p[:,0]),np.interp(new_t,t,p[:,1])]
            new=old*(1-blend[:,None])+new*blend[:,None]
            final_at_observations=np.c_[np.interp(t,new_t,new[:,0]),np.interp(t,new_t,new[:,1])]
            final_error=np.linalg.norm(final_at_observations-centres,axis=1)[weights>.9]
            assert max(final_error)<1.8
            check.update(final_source_centre_max_pixels=float(final_error.max()),
                         final_source_centre_rms_pixels=float(np.sqrt(np.mean(final_error**2))))
            newq=np.vstack([q[:start],new]);paths[key]=newq[::-1] if reverse else newq
            for index,(point,target,w,kind) in enumerate(zip(p,centres,weights,kinds)):
                rows.append([name,key,entry['level'],index,*point,*target,w,kind])
            repairs.append(dict(component=key,level=entry['level'],branch=entry['branch'],
                modified_source_interval=[q[start].tolist(),q[-1].tolist()],measured_source_samples=int((weights>.9).sum()),
                inferred_source_samples=int((weights<.9).sum()),fit=check,
                method='One C2 cubic B-spline for the whole local U; native isolated stroke centres weighted as observations, text/frame regions downweighted. Quintic transition at the body cut.',
                maximum_old_to_new_pixels=float(np.linalg.norm(new-old,axis=1).max()),CFD_used=False))
        check=topology(paths,g)
        np.savez_compressed(OUT/(name.lower()+'_native_reference_segments.npz'),**paths)
        native_sets[name]=(paths,image)
        for key,p in paths.items():
            entry=panel['branch_assignment'][key];common[f"{name}_T{entry['level']:.2f}_{entry['branch']}"]=physical(p,g)
        records[name]=dict(panel)
        records[name]['native_source_file']=str((OUT/(name.lower()+'_native_reference_segments.npz')).relative_to(R))
        records[name]['parent_source_vectors_sha256']=hashlib.sha256(source.read_bytes()).hexdigest()
        records[name]['source_vectors_sha256']=hashlib.sha256((R/records[name]['native_source_file']).read_bytes()).hexdigest()
        records[name]['outlet_c2_repairs']=repairs;records[name]['topology']=check
        print(name,[(p['level'],p['fit']['final_source_centre_max_pixels']) for p in repairs], 'topology',check)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','T_over_Tinf','branch','point','source_pixel_x','source_pixel_y','x_minus_xn_over_R','y_over_R'])
        for name,(paths,_) in native_sets.items():
            g=records[name]['independent_geometry_registration']
            for key,p in paths.items():
                entry=records[name]['branch_assignment'][key];xy=physical(p,g)
                w.writerows([name,key,entry['level'],entry['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(p,xy)))
    with (OUT/'source_centre_observations.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','sample','seed_pixel_x','seed_pixel_y','measured_centre_x','measured_centre_y','weight','source_kind']);w.writerows(rows)
    record=dict(meta,panels=records,status='PASS_DIGITISATION_CROSSCHECK' if all(p['topology']['passed'] for p in records.values()) else 'NEEDS_TOPOLOGY_REVIEW',
        parent_crossvalidation_sha256=hashlib.sha256((BASE/'crossvalidation.json').read_bytes()).hexdigest(),
        source_only_outlet_c2_reconstruction=True,CFD_field_loaded=False,paper_replaced=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    # Identical native windows before and after; this QA never loads CFD data.
    fig,axs=plt.subplots(2,2,figsize=(10,7.5),constrained_layout=True)
    for row,(name,(paths,image)) in enumerate(native_sets.items()):
        original=np.load(R/meta['panels'][name]['native_source_file'])
        xlim=(235,362) if name=='Kopriva' else (230,348)
        ylim=(962,850) if name=='Kopriva' else (953,848)
        for col in [0,1]:
            ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
            collection=original if col==0 else paths
            for key in collection:
                p=collection[key];ax.plot(p[:,0],p[:,1],color='#e64135',lw=.7)
            ax.set_xlim(*xlim);ax.set_ylim(*ylim);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(name+(' — previous' if col==0 else ' — revised C2'),fontsize=11)
    fig.savefig(R/'figures_new/short_completion/temperature_outlet_c2_source_check.png',dpi=230);plt.close(fig)

if __name__=='__main__':main()
