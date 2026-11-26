"""Correct only the three blue terminal tails from native source plateaus.

The old endpoint tangent is not a source observation. Read isolated native
strokes afresh; preserve their direction and avoid endpoint overshoot. No CFD
data are loaded. Other curves and both source geometry calibrations are fixed.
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

BASE=R/'results/temperature_outlet_c2'
OUT=R/'results/temperature_outlet_direction'

def black_runs(image,x):
    ids=np.flatnonzero(image[:,x]<128)
    return [q for q in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(q)]

def upper_tail(p):
    return p[::-1] if p[0,1]<p[-1,1] else p

def isolated_observations(image,q,g,start):
    # The source curve identifies the level; coordinates come from the image.
    j=int(np.argmin(q[:,0]));tail=q[j:]
    last=int(np.floor(g['outlet_shear']*q[-1,1]+g['outlet_intercept']-2.1))
    readings=[]
    for x in range(start,last+1):
        seed=float(np.interp(x,tail[:,0],tail[:,1]));candidates=[]
        for run in black_runs(image,x):
            if 2<=len(run)<=6 and abs(float(run.mean())-seed)<2.2:
                candidates.append((abs(float(run.mean())-seed),float(run.mean()),int(run[0]),int(run[-1])))
        candidates.sort()
        if candidates and (len(candidates)==1 or candidates[1][0]-candidates[0][0]>1):
            _,y,lo,hi=candidates[0]
            readings.append(dict(x=float(x),y=y,ink_y0=lo,ink_y1=hi,
                z=y-g['flow_axis_slope']*(x-50)))
    return readings

def model_at_x(model,x):
    k=np.array(model['spline_knots']);co=np.array(model['spline_control_points'])
    tt=np.linspace(k[0],k[-1],1800);curve=h.basis(tt,k)@co;j=int(np.argmin(curve[:,0]))
    t=float(np.interp(x,curve[j:,0],tt[j:]));eps=.002
    for _ in range(6):
        p=h.basis(np.array([t]),k)[0]@co
        d=(h.basis(np.array([t+eps]),k)[0]-h.basis(np.array([t-eps]),k)[0])@co/(2*eps)
        t-=(p[0]-x)/d[0]
    p=h.basis(np.array([t]),k)[0]@co
    plus=h.basis(np.array([t+eps]),k)[0]@co;minus=h.basis(np.array([t-eps]),k)[0]@co
    v=(plus-minus)/(2*eps);acc=(plus-2*p+minus)/eps**2
    return p,float(v[1]/v[0]),float((acc[1]*v[0]-v[1]*acc[0])/v[0]**3)

def monotone_bridge(model,g,readings):
    a=g['flow_axis_slope']
    # Work backwards from the final clear column. A <=0.5px change in the
    # raster centre cannot resolve a new terminal tilt. Its near-flat source
    # direction is represented parallel to the independently fitted flow axis.
    plateau=[readings[-1]]
    for point in readings[-2::-1]:
        if plateau[-1]['x']-point['x']>1.5:break
        ys=[p['y'] for p in plateau]+[point['y']]
        if max(ys)-min(ys)>.5:break
        plateau.append(point)
    plateau=plateau[::-1]
    assert len(plateau)>=3,plateau
    z_end=float(np.median([p['z'] for p in plateau]));xb=plateau[0]['x']
    source_before=[p['z'] for p in readings if xb-9<=p['x']<xb-1]
    direction=np.sign(z_end-np.median(source_before)) if source_before else -1.
    M=np.array([[1,1,1],[3,4,5],[6,12,20]],float)
    candidates=[]
    knots=np.array(model['spline_knots']);controls=np.array(model['spline_control_points'])
    probe=h.basis(np.linspace(knots[0],knots[-1],900),knots)@controls
    minimum_x=float(probe[:,0].min())
    # Prefer a broad gradual transition within the observed branch. A very
    # short graft can be C2 yet still look like an artificial small step.
    for span in [28,24,20,18,16,14,12,10,8]:
        xa=xb-span
        if xa<=minimum_x+2.5:continue
        p,slope,curvature=model_at_x(model,xa)
        z0=p[1]-a*(xa-50);dz=slope-a
        delta=z_end-z0
        if abs(delta)<1e-6 or direction*delta<0:continue
        c=np.zeros(6);c[:3]=[z0,span*dz,span**2*curvature/2]
        c[3:]=np.linalg.solve(M,np.array([z_end-c[:3].sum(),-c[1]-2*c[2],-2*c[2]]))
        u=np.linspace(0,1,400);z=np.polynomial.polynomial.polyval(u,c)
        derivative=np.polynomial.polynomial.polyval(u,np.arange(1,6)*c[1:])/span
        if np.min(np.sign(delta)*derivative)<-1e-6:continue
        if z.min()<min(z0,z_end)-1e-6 or z.max()>max(z0,z_end)+1e-6:continue
        # Check against raw isolated source centres, not against the previous
        # interpolation or the present solution.
        local=[p for p in readings if p['x']>=xa]
        errors=[]
        for point in local:
            val=np.polynomial.polynomial.polyval((point['x']-xa)/span,c) if point['x']<xb else z_end
            errors.append(abs(val-point['z']))
        if max(errors)>1.25:continue
        candidates.append((xa,xb,c,local,errors))
        break
    if not candidates:raise RuntimeError('No source-consistent monotone C2 terminal bridge')
    xa,xb,c,local,errors=candidates[0]
    xend=(g['outlet_shear']*(z_end-50*a)+g['outlet_intercept'])/(1-g['outlet_shear']*a)
    xx=np.linspace(xa,xend,int((xend-xa)*5)+1);u=np.minimum((xx-xa)/(xb-xa),1.)
    zz=np.polynomial.polynomial.polyval(u,c);yy=zz+a*(xx-50)
    new=np.c_[xx,yy]
    return new,dict(native_readings=readings,terminal_plateau=plateau,
        plateau_z=z_end,plateau_start_pixel_x=xb,bridge_start_pixel_x=xa,
        bridge_coefficients=c.tolist(),native_outlet_end=new[-1].tolist(),
        final_native_slope=a,final_physical_slope=0.,
        max_native_readout_deviation_pixels=max(errors),rms_native_readout_deviation_pixels=float(np.sqrt(np.mean(np.square(errors)))),
        source_trend_sign=float(direction),no_overshoot=True,
        terminal_direction_basis='Final contiguous source plateau, native centre variation <=0.5px; direction parallel to the independently fitted source flow axis within raster resolution.',
        old_endpoint_tangent_reused=False,CFD_used=False)

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    image=np.array(Image.open(R/'results/temperature_kopriva_upper/upper_source_reflected.png').convert('L'))
    panel=meta['panels']['Kopriva'];g=panel['independent_geometry_registration']
    old=np.load(R/panel['native_source_file']);blue={key:old[key].copy() for key in old.files}
    repairs=[]
    for repair in panel['outlet_c2_repairs']:
        if repair['level'] not in [5.,4.75,4.5]:continue
        key=repair['component'];q=upper_tail(blue[key])
        readings=isolated_observations(image,q,g,330 if repair['level']!=4.5 else 338)
        new,record=monotone_bridge(repair['fit'],g,readings)
        indices=np.flatnonzero(q[:,0]<new[0,0]);i=int(indices[-1])
        revised=np.vstack([q[:i+1],new])
        blue[key]=revised[::-1] if old[key][0,1]<old[key][-1,1] else revised
        record.update(component=key,level=repair['level'],old_outlet_end=q[-1].tolist(),
            old_terminal_native_slope=float(np.polyfit(q[-25:,0],q[-25:,1],1)[0]),
            modified_source_interval=[new[0].tolist(),new[-1].tolist()],unchanged_prefix_points=i+1)
        repairs.append(record)
        print('T',repair['level'],'plateau columns',[p['x'] for p in record['terminal_plateau']],
              'old slope',record['old_terminal_native_slope'],'new physical slope',0.,'source max',record['max_native_readout_deviation_pixels'])
    records={};common={};sets={}
    for name,panel in meta['panels'].items():
        original=np.load(R/panel['native_source_file']);paths=blue if name=='Kopriva' else {k:original[k].copy() for k in original.files}
        geom=panel['independent_geometry_registration'];check=topology(paths,geom);assert check['passed'],check
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        records[name]=dict(panel);records[name].update(native_source_file=str(file.relative_to(R)),
            parent_source_vectors_sha256=hashlib.sha256((R/panel['native_source_file']).read_bytes()).hexdigest(),
            source_vectors_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),topology=check)
        if name=='Kopriva':
            records[name]['terminal_direction_repairs']=repairs
            for parent_fit in records[name]['outlet_c2_repairs']:
                patch=next((v for v in repairs if v['component']==parent_fit['component']),None)
                if patch:
                    parent_fit['terminal_patch_supersedes_parent_spline_after_source_x']=patch['bridge_start_pixel_x']
                    parent_fit['current_model_representation']='Parent cubic spline before the patch; C2 quintic transition, then source-resolved terminal plateau. Old endpoint tangent/position are superseded by the recorded source plateau.'
        sets[name]=paths
        for key,p in paths.items():
            entry=panel['branch_assignment'][key];common[f"{name}_T{entry['level']:.2f}_{entry['branch']}"]=physical(p,geom)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','source_pixel_x','source_pixel_y','x_minus_xn_over_R','y_over_R'])
        for name,paths in sets.items():
            for key,p in paths.items():
                entry=records[name]['branch_assignment'][key];xy=physical(p,records[name]['independent_geometry_registration'])
                w.writerows([name,key,entry['level'],entry['branch'],j,*v,*z] for j,(v,z) in enumerate(zip(p,xy)))
    record=dict(meta,panels=records,status='PASS_DIGITISATION_CROSSCHECK',
        source_direction_constraints=True,source_plateau_tail_fits=3,paper_replaced=False,CFD_field_loaded=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    fig,axs=plt.subplots(3,2,figsize=(9.4,6.6),constrained_layout=True)
    for row,repair in enumerate(repairs):
        key=repair['component'];readings=repair['native_readings'];start=repair['bridge_start_pixel_x'];end=repair['native_outlet_end'][0]
        for col in [0,1]:
            ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
            q=upper_tail(old[key]);ax.plot(q[:,0],q[:,1],color='#f6a13c',lw=1,ls='--',label='Previous')
            if col:
                q=upper_tail(blue[key]);ax.plot(q[:,0],q[:,1],color='#17b9e3',lw=1.1,label='Corrected')
            else:
                ax.scatter([p['x'] for p in readings],[p['y'] for p in readings],s=8,color='#17b9e3',label='Native centres')
            y=repair['plateau_z']+g['flow_axis_slope']*((start+end)/2-50)
            ax.set_xlim(start-2,end+2);ax.set_ylim(y+6,y-5);ax.set_aspect('equal')
            ax.set_xticks([]);ax.set_yticks([]);ax.set_title(f"T/Tinf={repair['level']:.2f}: "+('source readings' if not col else 'terminal direction preserved'),fontsize=9)
    axs[0,0].legend(fontsize=7,loc='upper left');axs[0,1].legend(fontsize=7,loc='upper left')
    fig.savefig(R/'figures_new/short_completion/temperature_blue_terminal_direction_check.png',dpi=230);plt.close(fig)

if __name__=='__main__':main()
