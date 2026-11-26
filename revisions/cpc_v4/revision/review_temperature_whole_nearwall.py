"""Source-position audit and full near-wall transitions, with explicit imputation.

Contract: independently correct readable upper-panel positions on native ink;
estimate lower-vs-upper radial offsets only from readable lower-panel ink;
use that measured relative offset to illustrate the obscured continuation.
All inferred parts are labelled in source data, never independent validation.
No calculated solution coordinates or values enter this reconstruction.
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
from smooth_reference_outlet_curves import source_centres,resample
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv
BASE=R/'results/temperature_nearwall_direction'
OUT=R/'results/temperature_whole_nearwall'
FIG=R/'figures_new/short_completion'
BOXES=dict(Kopriva=[(64,785,106,812)],Zhong=[(128,755,149,785),(145,784,166,807),(156,795,179,819)])

def polar(xy):return np.degrees(np.arctan2(-xy[:,1],1-xy[:,0])),np.hypot(xy[:,0]-1,xy[:,1])
def xy_of(phi,r):
    th=np.radians(phi);return np.c_[1-r*np.cos(th),-r*np.sin(th)]
def native(xy,g):
    rhs=np.c_[g['x_pixels_per_radius']*(xy[:,0]-1)+g['outlet_intercept'],g['y_pixels_per_radius']*xy[:,1]-g['flow_axis_pixel_y']+50*g['flow_axis_slope']]
    return np.linalg.solve(np.array([[1,-g['outlet_shear']],[g['flow_axis_slope'],-1]]),rhs.T).T
def orient(p,g):
    xy=physical(p[[0,-1]],g);rev=int(np.argmin(np.hypot(xy[:,0]-1,xy[:,1])))==1
    return p[::-1] if rev else p,rev
def early_monotone(xy):
    ph,rr=polar(xy);peak=int(np.argmax(ph));ids=np.arange(peak+1)
    keep=np.r_[True,np.diff(ph[:peak+1])>1e-7]
    return ph[ids][keep],rr[ids][keep]

def position_fit(q,image,g,name):
    # Recheck the whole first 65 native pixels, rather than a single tangent.
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
    j=min(int(np.searchsorted(arc,65.)),len(q)-10);t,p=resample(q[:j+1],.55);L=t[-1]
    target,w,kind=source_centres(p,t,image<128,BOXES[name],g);good=w>.9
    w[~good]=0;assert good.sum()>8
    tangent=np.gradient(p,t,axis=0);tangent/=np.linalg.norm(tangent,axis=1)[:,None]
    normals=np.c_[-tangent[:,1],tangent[:,0]];shift=np.sum((target-p)*normals,axis=1)
    k=np.r_[np.repeat(0.,4),np.arange(14.,L-7,14.),np.repeat(L,4)]
    B=basis(t,k);n=B.shape[1];tt=np.linspace(.001,L-.001,300)
    D=deriv(tt,k,order=2)*np.sqrt(L/len(tt));C=np.vstack([basis(np.array([L]),k)[0],deriv(np.array([L-1e-6]),k,order=1)[0],deriv(np.array([L-1e-6]),k,order=2)[0],deriv(np.array([1e-6]),k,order=2)[0]])
    A=B*w[:,None];H=A.T@A+2000*D.T@D+np.eye(n)*1e-10
    K=np.block([[H,C.T],[C,np.zeros((len(C),len(C)))]])
    co=np.linalg.lstsq(K,np.r_[A.T@(shift*w),np.zeros(len(C))],rcond=None)[0][:n]
    # This correction is sub-pixel source-centre adjustment, not a reference
    # alignment to another method. Limit extrapolation where no ink resolves.
    correction=B@co
    if np.max(abs(correction))>1.5:correction*=1.5/np.max(abs(correction))
    adjusted=p+correction[:,None]*normals
    # Quintic source-side join leaves all body coordinates outside this local
    # window bit-identical, including the original end point at the join.
    blend=np.clip((L-t)/8,0,1);blend=blend**3*(10-15*blend+6*blend**2)
    adjusted=p+(adjusted-p)*blend[:,None]
    error=np.linalg.norm(adjusted-target,axis=1)[good]
    assert error.max()<1.85,(name,error.max())
    new=np.vstack([adjusted[:-1],q[j:]])
    return new,dict(native_position_correction_max_pixels=float(np.max(np.linalg.norm(adjusted-p,axis=1))),
        native_source_centre_max_pixels=float(error.max()),source_centre_rms_pixels=float(np.sqrt(np.mean(error**2))),
        direct_native_centres=target[good].tolist(),fitted_native_centres=adjusted[good].tolist(),
        source_centres_count=int(good.sum()),source_join=q[j].tolist(),source_join_index=j,
        no_computed_solution_used=True)

def radius_template(phi,ph,rr):
    out=np.interp(phi,ph,rr)
    below=phi<ph[0]
    if below.any():
        window=(ph<=ph[0]+2.8)
        a=np.polyfit(ph[window]-ph[0],np.log(np.maximum(rr[window]-1,.002)),1)
        # Only a short continuation of this source's own near-wall thickness.
        out[below]=1+np.exp(np.polyval(a,phi[below]-ph[0]))
    return out

def main():
    OUT.mkdir(exist_ok=True);meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    rawmeta=json.loads((R/'results/temperature_transition_review/crossvalidation.json').read_text(encoding='utf8'))
    sets={name:{k:z[k].copy() for k in z.files} for name,p in meta['panels'].items() for z in [np.load(R/p['native_source_file'])]}
    records=[];upper=meta['panels']['Kopriva'];ug=upper['independent_geometry_registration']
    upper_image=np.array(Image.open(R/'results/temperature_kopriva_upper/upper_source_reflected.png').convert('L'))
    for key,e in upper['branch_assignment'].items():
        if e['branch']!='shock_facing' or not 5.5<=e['level']<=7.25:continue
        q,rev=orient(sets['Kopriva'][key],ug);new,check=position_fit(q,upper_image,ug,'Kopriva')
        sets['Kopriva'][key]=new[::-1] if rev else new
        records.append(dict(reference='Kopriva',component=key,level=e['level'],kind='independent_native_position_refit',fit=check))
    lower=meta['panels']['Zhong'];lg=lower['independent_geometry_registration']
    lower_source=np.load(R/rawmeta['panels']['Zhong']['native_source_file'])
    image=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    for level in [6.75,6.5,6.25,6.]:
        key=next(k for k,e in lower['branch_assignment'].items() if e['level']==level and e['branch']=='shock_facing')
        bkey=next(k for k,e in upper['branch_assignment'].items() if e['level']==level and e['branch']=='shock_facing')
        b,brev=orient(sets['Kopriva'][bkey],ug);bp,br=early_monotone(physical(b,ug))
        q,rev=orient(lower_source[key],lg);xy=physical(q,lg);ph,rr=polar(xy)
        peak=int(np.argmax(ph));join=int(np.searchsorted(np.maximum.accumulate(ph[:peak+1]),min(ph[0]+2.4,bp[-1]-.35)))
        join=max(15,min(join,peak-6));t,seed=resample(q[:join+1],.5)
        centres,w,kinds=source_centres(seed,t,image<128,BOXES['Zhong'],lg)
        obsph,obsr=polar(physical(centres,lg));good=(w>.9)&(obsph>=bp[0])&(obsph<=bp[-1]-.2)
        assert good.sum()>8,(level,int(good.sum()))
        offsets=obsr[good]-np.interp(obsph[good],bp,br)
        offset=float(np.median(offsets));assert abs(offset)<.035,(level,offset)
        previous,_=orient(sets['Zhong'][key],lg);previous_phi,_=polar(physical(previous[:1],lg))
        phi_start=float(min(bp[0],previous_phi[0]));phi_end=float(ph[join])
        grid=np.linspace(phi_start,phi_end,max(160,int((phi_end-phi_start)*50)))
        template=radius_template(grid,bp,br)+offset
        own_radius=np.interp(grid,ph[:join+1],rr[:join+1])
        # Transition across the complete position overlap. No end slope is
        # pinned: both the position and curvature evolve from source evidence.
        blend=np.clip((grid-ph[0])/(phi_end-ph[0]),0,1);blend=blend**3*(10-15*blend+6*blend**2)
        radius=template*(1-blend)+own_radius*blend
        assert radius.min()>1.001
        native_new=native(xy_of(grid,radius),lg)
        result=np.vstack([native_new[:-1],q[join:]])
        sets['Zhong'][key]=result[::-1] if rev else result
        # Display the upper template over the same near-wall angular extent;
        # any extension before its visible end is also marked as inferred.
        if phi_start<bp[0]-.001:
            extphi=np.linspace(phi_start,bp[0],max(30,int((bp[0]-phi_start)*50)))
            ext=native(xy_of(extphi,radius_template(extphi,bp,br)),ug)
            b=np.vstack([ext[:-1],b]);sets['Kopriva'][bkey]=b[::-1] if brev else b
        obs_pred=radius_template(obsph[good],bp,br)+offset
        obs_blend=np.clip((obsph[good]-ph[0])/(phi_end-ph[0]),0,1);obs_blend=obs_blend**3*(10-15*obs_blend+6*obs_blend**2)
        pred_r=obs_pred*(1-obs_blend)+np.interp(obsph[good],ph[:join+1],rr[:join+1])*obs_blend
        reconstructed=native(xy_of(obsph[good],pred_r),lg)
        residual=np.linalg.norm(reconstructed-centres[good],axis=1)
        assert residual.max()<2.2,(level,float(residual.max()))
        check=dict(source_radius_offset=offset,source_radius_offsets=offsets.tolist(),source_physical_angle_start=phi_start,
            upper_visible_angle_start=float(bp[0]),lower_visible_angle_start=float(ph[0]),join_angle=phi_end,
            lower_source_join=q[join].tolist(),lower_source_join_index=join,
            readable_source_position_max_pixels=float(residual.max()),direct_lower_centres=centres[good].tolist(),
            fitted_lower_centres=reconstructed.tolist(),source_offset_sample_count=int(good.sum()),
            physical_angles=grid.tolist(),reconstructed_radii=radius.tolist(),
            upper_template_angles=bp.tolist(),upper_template_radii=br.tolist(),
            full_interval_position_and_curvature_blend=True,computed_coordinates_used=False,
            obscured_continuation_independent_validation=False)
        records.append(dict(reference='Zhong',component=key,upper_component=bkey,level=level,kind='paired_source_position_transition',fit=check))
        print(level,'source offset',offset,'position max',residual.max(),flush=True)
    common={}
    for name,paths in sets.items():
        panel=meta['panels'][name];check=topology(paths,panel['independent_geometry_registration']);assert check['passed'],(name,check)
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        panel.update(native_source_file=str(file.relative_to(R)),source_vectors_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),topology=check)
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,panel['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind'])
        for name,paths in sets.items():
            panel=meta['panels'][name]
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,panel['independent_geometry_registration']);ph,_=polar(xy)
                repair=next((a for a in records if a['kind']=='paired_source_position_transition' and (a['component']==key and name=='Zhong' or a['upper_component']==key and name=='Kopriva')),None)
                for j,(a,b) in enumerate(zip(p,xy)):
                    support='parent_source_trace'
                    if repair is not None:
                        f0=repair['fit'];visible=f0['lower_visible_angle_start'] if name=='Zhong' else f0['upper_visible_angle_start']
                        if ph[j]<visible:support='obscured_paired_source_reconstruction' if name=='Zhong' else 'obscured_own_source_continuation'
                        elif ph[j]<=f0['join_angle']:support='readable_source_position_transition'
                    w.writerow([name,key,e['level'],e['branch'],j,*a,*b,support])
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',whole_nearwall_repairs=records,
        parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),
        source_offset_reconstruction_disclosed=True,paper_replaced=False,computed_field_loaded_for_fit=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    diagnostics(meta,sets)

def diagnostics(meta,sets):
    image=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    parent=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    fig,axs=plt.subplots(2,3,figsize=(12,9),constrained_layout=True)
    for row,name in enumerate(['Kopriva','Zhong']):
        old=np.load(R/parent['panels'][name]['native_source_file'])
        for col in range(3):
            ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
            if col:
                paths=old if col==1 else sets[name]
                for p in paths.values():ax.plot(p[:,0],1280-p[:,1] if name=='Kopriva' else p[:,1],color='#e89a32' if col==1 else '#159fe4',lw=.7)
            ax.set_xlim(123,225);ax.set_ylim((545,420) if name=='Kopriva' else (855,745));ax.set_aspect('equal')
            ax.set_title(name+': '+['Original','Previous','Whole-position review'][col])
    fig.savefig(FIG/'temperature_whole_nearwall_source_positions.png',dpi=220);plt.close(fig)

if __name__=='__main__':main()
