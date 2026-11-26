"""Whole source-only U-turn and outlet reconstruction; no CFD field loaded.

Python figure contract: inspect both original panels over the complete turn,
recover readable native columns, constrain the independently calibrated frame,
and join the complete local curve to its unchanged body. Explicitly distinguish
direct ink centres, visible-edge estimates and covered-numeral continuations.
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
from smooth_reference_outlet_curves import source_centres,resample,SPECS
from recover_temperature_outlet_segments import recover
from refit_reference_outlet_naturally import native_column_centres
from crossvalidate_temperature_panels import physical,topology
BASE=R/'results/temperature_whole_nearwall'
OUT=R/'results/temperature_whole_outlet'
FIG=R/'figures_new/short_completion'
ORTHOGONAL_HEAD=False
DIAGNOSTIC_NAME='temperature_whole_outlet_source_check.png'

def readings(name,level,image,p,g):
    if name=='Kopriva':
        m=json.loads((R/'results/temperature_kopriva_upper/extraction_manifest.json').read_text(encoding='utf8'))
        rows=m['recovered_outlet_tails'][{5.25:0,5.:1,4.75:2,4.5:3}[level]]['source_readings']
    else:
        m=json.loads((R/'results/temperature_outlet_recovery/extraction_manifest.json').read_text(encoding='utf8'))
        if level==4.5:
            q=native_column_centres(image,p,g,335)
            rows=[dict(x=float(x),y=float(y),kind='isolated_native_run_centre') for x,y in q]
        else:
            spec=next(s for s in m['branches'] if s['name']==f'{level:.2f}_upper_return')
            rows=recover(image<128,spec['anchors'],spec['start'],spec['end'],spec['edge'])
            if level in [5.,4.75]:
                for row in rows:
                    if 305<=row['x']<=321:row.update(y=None,kind='printed_numeral_occlusion')
    return [r for r in rows if r.get('y') is not None]

def fit_whole(q,image,g,name,entry,orthogonal_head=False):
    # q is oriented from the lower arm / body to the upper outlet arm.
    inner=entry['branch']=='inner_return';level=entry['level']
    # Add the short missing frame gap to the PARAMETER interval first. A frame
    # constraint placed at the old truncated sample would otherwise compete
    # against that readable source point at the same parameter value.
    if inner:
        for reverse in [False,True]:
            arm=q[::-1] if reverse else q
            end=arm[0];v=end-arm[min(16,len(arm)-1)];v/=np.linalg.norm(v)
            length=(g['outlet_shear']*end[1]+g['outlet_intercept']-end[0])/(v[0]-g['outlet_shear']*v[1])
            if .05<length<12:
                arm=np.vstack([end+v*length,arm]);q=arm[::-1] if reverse else arm
    ar=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
    ids=np.flatnonzero((q[:,1]>q[-1,1]-15)&(q[:,1]<q[-1,1]+60))
    turn=int(ids[np.argmin(q[ids,0])]);start=0 if inner else int(np.searchsorted(ar,max(0,ar[turn]-65.)))
    local=q[start:];t,p=resample(local,.5);L=t[-1];turn_t=float(t[np.argmin(p[:,0])])
    assert 3<turn_t<L-3,(name,level,turn_t,L)
    target,w,kinds=source_centres(p,t,image<128,SPECS[name]['boxes'],g);w[w<.9]=0
    rows=readings(name,level,image,p,g);columns=np.array([[r['x'],r['y']] for r in rows],float)
    assert len(columns)>=4,(name,level)
    colw=np.array([1.7 if r['kind']=='isolated_native_run_centre' else .65 for r in rows])
    j=int(np.argmin(p[:,0]));ct=np.interp(columns[:,0],p[j:,0],t[j:])
    # Endpoint height comes from the last readable source columns; no inherited
    # horizontal tangent or numerical-comparison curve is used.
    # Use a wider readable span: fitting the last few raster columns alone
    # amplified a one-pixel stroke-width change into an apparent outlet curl.
    last=columns[columns[:,0]>=columns[-1,0]-25]
    if len(last)<4:last=columns[-4:]
    fit=np.polyfit(last[:,0]-last[-1,0],last[:,1],1)
    approximate_x=g['outlet_shear']*last[-1,1]+g['outlet_intercept']
    end_height=float(np.polyval(fit,approximate_x-last[-1,0]))
    obs_t=np.r_[t,ct,L];obs=np.vstack([target,columns,[approximate_x,end_height]])
    weights=np.r_[w,colw,1.5]
    if inner:
        # Continue the lower arm to its same native frame. The last clear
        # points before digit 2 remain the only height evidence for that case.
        if name=='Zhong' and level==4.5:
            prior=json.loads((R/'results/temperature_outlet_recovery/extraction_manifest.json').read_text(encoding='utf8'))['digit_2_reconstructed_tail']
            start_height=float(prior['estimated_outlet'][1]);start_kind='source_tangent_continuation_under_digit_2'
        else:
            arc0=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
            use=(arc0<12)&(arc0>2);co=np.polyfit(p[use,0],p[use,1],1)
            xframe=g['outlet_shear']*p[0,1]+g['outlet_intercept'];start_height=float(np.polyval(co,xframe));start_kind='local_source_lower_arm_tangent'
        obs_t=np.r_[obs_t,0.];obs=np.vstack([obs,[g['outlet_shear']*start_height+g['outlet_intercept'],start_height]])
        weights=np.r_[weights,1.5]
    else:start_height=None;start_kind=None
    nodes=np.unique(np.r_[np.arange(12.,L-5,12.),np.arange(max(3,turn_t-15),min(L-3,turn_t+15),3.)])
    k=np.r_[np.repeat(0.,4),nodes,np.repeat(L,4)];B=basis(obs_t,k);n=B.shape[1]
    grid=np.linspace(.001,L-.001,max(200,int(L*2)));D=deriv(grid,k,order=2)*np.sqrt(L/len(grid))
    b0=basis(np.array([0.]),k)[0];bn=basis(np.array([L]),k)[0]
    C=[];val=[]
    def scalar(b,axis,value):
        row=np.zeros(2*n);row[axis*n:(axis+1)*n]=b;C.append(row);val.append(value)
    def frame(b):C.append(np.r_[b,-g['outlet_shear']*b]);val.append(g['outlet_intercept'])
    frame(bn)
    for axis in [0,1]:scalar(deriv(np.array([L-1e-6]),k,order=2)[0],axis,0.)
    if orthogonal_head:
        dn=deriv(np.array([L-1e-6]),k,order=1)[0]
        # Horizontal tangent in the common physical axes, hence normal to
        # the vertical outlet. This is the user's reconstruction condition.
        C.append(np.r_[-g['flow_axis_slope']*dn,dn]);val.append(0.)
    if inner:
        frame(b0)
        for axis in [0,1]:scalar(deriv(np.array([1e-6]),k,order=2)[0],axis,0.)
    else:
        # Source body-side C2 join using a broader local cubic estimate.
        more=q[max(0,start-8):min(len(q),start+12)];ss=ar[max(0,start-8):min(len(q),start+12)]-ar[start]
        co0=np.polynomial.polynomial.polyfit(ss,more,3)
        for axis in [0,1]:
            scalar(b0,axis,q[start,axis]);scalar(deriv(np.array([1e-6]),k,order=1)[0],axis,co0[1,axis]);scalar(deriv(np.array([1e-6]),k,order=2)[0],axis,2*co0[2,axis])
    C=np.array(C);val=np.array(val);A=B*weights[:,None];rhs=obs*weights[:,None];candidates=[];attempts=[]
    if orthogonal_head:
        sign={('Kopriva',5.25):1.,('Kopriva',5.):1.,('Kopriva',4.75):-1.,('Kopriva',4.5):-1.,
              ('Zhong',5.25):1.,('Zhong',5.):1.,('Zhong',4.75):1.,('Zhong',4.5):-1.}[name,level]
        gt=np.linspace(max(turn_t+4,L-35),L-1e-6,100);dhead=deriv(gt,k,order=1)
        G=np.c_[-sign*g['flow_axis_slope']*dhead,sign*dhead]
    for penalty in [10240.,2560.,640.,160.,40.,10.]:
        H=A.T@A+penalty*D.T@D+np.eye(n)*1e-10;HH=np.block([[H,np.zeros_like(H)],[np.zeros_like(H),H]])
        K=np.block([[HH,C.T],[C,np.zeros((len(C),len(C)))]])
        ff=np.r_[A.T@rhs[:,0],A.T@rhs[:,1]]
        if orthogonal_head:
            answer,_=qp_admm(HH,ff,G,np.zeros(len(G)),C,val)
        else:answer=np.linalg.lstsq(K,np.r_[ff,val],rcond=None)[0][:2*n]
        co=np.c_[answer[:n],answer[n:]];pred=B@co;err=np.linalg.norm(pred-obs,axis=1)
        direct=np.r_[w>.9,colw>1,False,np.array([False]) if inner else np.array([],bool)]
        colerr=err[len(t):len(t)+len(columns)]
        attempts.append(dict(penalty=penalty,max_direct=float(err[direct].max()),p95=float(np.quantile(err[direct],.95)),max_columns=float(colerr.max())))
        if err[direct].max()>1.9 or np.quantile(err[direct],.95)>1.3 or colerr.max()>1.7:continue
        tt=np.linspace(0,L,int(L*5)+1);curve=basis(tt,k)@co;dt=deriv(tt[1:-1],k,order=1)@co
        signs=np.sign(dt[:,0][abs(dt[:,0])>.03]);turns=int(np.sum(signs[1:]!=signs[:-1]))
        if turns!=1 or np.linalg.norm(dt,axis=1).min()<.12:continue
        frame_excess=curve[:,0]-g['outlet_shear']*curve[:,1]-g['outlet_intercept']
        if frame_excess.max()>.03:continue
        if abs(curve[-1,1]-end_height)>.8:continue
        if inner and abs(curve[0,1]-start_height)>1.0:continue
        check=dict(source_knots=k.tolist(),source_controls=co.tolist(),source_length=L,source_turn_t=turn_t,
            source_body_start_index=start,unchanged_body_prefix_points=start,whole_turn_in_fit=True,
            direct_source_max_pixels=float(err[direct].max()),direct_source_rms_pixels=float(np.sqrt(np.mean(err[direct]**2))),
            source_column_max_pixels=float(colerr.max()),source_columns=rows,source_column_parameters=ct.tolist(),
            native_observations=obs.tolist(),observation_weights=weights.tolist(),observation_parameters=obs_t.tolist(),
            direct_observation_mask=direct.tolist(),source_frame_end_height_prior=end_height,
            frame_height_readable_window_pixels=25,frame_height_source_linear_coefficients=fit.tolist(),
            source_frame_start_height_prior=start_height,source_start_prior_kind=start_kind,
            end_slope_prescribed=orthogonal_head,horizontal_piece_attached=False,source_endpoint_count=2 if inner else 1,
            user_requested_outlet_normal_condition=orthogonal_head,
            head_monotone_sign=sign if orthogonal_head else None,
            head_monotone_start_t=float(gt[0]) if orthogonal_head else None,
            equality_max=float(np.max(abs(C@answer-val))),frame_excess_max=float(frame_excess.max()),
            penalty=penalty,x_direction_changes=turns,source_join=q[start].tolist(),
            inherited_frame_endpoints_not_position_targets=True,computed_field_used=False)
        candidates.append((curve,check));break
    if not candidates:raise RuntimeError(('whole source U fit failed',name,level,attempts))
    curve,check=candidates[-1];return np.vstack([q[:start],curve]),check

def main():
    OUT.mkdir(exist_ok=True);meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'));sets={};repairs=[]
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration'];z=np.load(R/panel['native_source_file']);paths={k:z[k].copy() for k in z.files}
        image=np.array(Image.open(R/SPECS[name]['image']).convert('L'))
        for key,e in panel['branch_assignment'].items():
            if not (e['branch']=='inner_return' or e['branch']=='shock_facing' and e['level'] in [5.25,5.]):continue
            p=paths[key];rev=bool(p[0,1]<p[-1,1]);q=p[::-1] if rev else p
            new,check=fit_whole(q,image,g,name,e,orthogonal_head=ORTHOGONAL_HEAD);paths[key]=new[::-1] if rev else new
            repairs.append(dict(reference=name,component=key,level=e['level'],branch=e['branch'],reverse=rev,fit=check))
            print(name,e['level'],'whole U',check['source_length'],'position',check['direct_source_max_pixels'],flush=True)
        check=topology(paths,g);assert check['passed'],(name,check)
        path=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(path,**paths)
        panel.update(native_source_file=str(path.relative_to(R)),source_vectors_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),topology=check);sets[name]=paths
    common={}
    for name,paths in sets.items():
        panel=meta['panels'][name]
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,panel['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',whole_outlet_repairs=repairs,parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),paper_replaced=False,computed_field_used_for_reference_fit=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    # Retain previous support labels for inherited segments in the canonical
    # CSV, and identify source-frame/glyph continuation in newly fitted U's.
    import csv as csv_module
    with (BASE/'reference_curves_common_coordinates.csv').open(encoding='utf8',newline='') as f:oldrows=list(csv_module.DictReader(f))
    oldsupport={}
    for row in oldrows:oldsupport.setdefault((row['reference'],row['component']),[]).append(row)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind'])
        for name,paths in sets.items():
            panel=meta['panels'][name];g=panel['independent_geometry_registration']
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,g);repair=next((r for r in repairs if r['reference']==name and r['component']==key),None)
                for j,(a,b) in enumerate(zip(p,xy)):
                    if repair is None:support=oldsupport[name,key][j]['support_kind']
                    else:
                        support='whole_turn_source_fit'
                        if a[0]>g['outlet_shear']*a[1]+g['outlet_intercept']-3 or any(x0-2<=a[0]<=x1+2 and y0-2<=a[1]<=y1+2 for x0,y0,x1,y1 in SPECS[name]['boxes']):support='source_frame_or_glyph_reconstruction'
                    w.writerow([name,key,e['level'],e['branch'],j,*a,*b,support])
    diagnostic(meta,sets)

def diagnostic(meta,sets):
    raw=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    parent=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    fig,axs=plt.subplots(2,3,figsize=(12,8),constrained_layout=True)
    for row,name in enumerate(['Kopriva','Zhong']):
        old=np.load(R/parent['panels'][name]['native_source_file'])
        for col in range(3):
            ax=axs[row,col];ax.imshow(raw,cmap='gray',interpolation='nearest')
            if col:
                paths=old if col==1 else sets[name]
                for p in paths.values():ax.plot(p[:,0],1280-p[:,1] if name=='Kopriva' else p[:,1],color='#e79931' if col==1 else '#159fe4',lw=.7)
            ax.set_xlim((235,365) if name=='Kopriva' else (230,349));ax.set_ylim((440,355) if name=='Kopriva' else (952,847));ax.set_aspect('equal')
            ax.set_title(name+': '+['Original','Previous','Whole-turn source fit'][col])
    fig.savefig(FIG/DIAGNOSTIC_NAME,dpi=230);plt.close(fig)

if __name__=='__main__':main()
