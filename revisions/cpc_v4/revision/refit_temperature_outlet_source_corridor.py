"""Whole-U native-source refit, with curvature fairing over the entire head.

Figure contract: test source agreement, not manufactured numerical coincidence.
Use the existing Python workflow, independent fixed geometry maps and original
scan. Recover each full local U from readable stroke centres; fit a single C2
spline with third-derivative fairing, an approximately normal outlet direction,
and an easing head curvature. No computed temperature field is read here.
The three-method comparison and source overlays remain preview-only.
"""
from pathlib import Path
import sys, json
R = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R/'revision'))
import refit_temperature_whole_outlet as h
import numpy as np

BASE = R/'results/temperature_whole_nearwall'
OUT = R/'results/temperature_outlet_source_corridor'


def refit(q, image, g, name, entry, orthogonal_head=True):
    inner = entry['branch'] == 'inner_return'
    level = entry['level']
    if inner:
        for reverse in [False, True]:
            arm = q[::-1] if reverse else q
            end = arm[0]
            v = end-arm[min(16, len(arm)-1)]
            v /= np.linalg.norm(v)
            length = (g['outlet_shear']*end[1]+g['outlet_intercept']-end[0])/(v[0]-g['outlet_shear']*v[1])
            if .05 < length < 12:
                arm = np.vstack([end+v*length, arm])
                q = arm[::-1] if reverse else arm
    ar = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
    ids = np.flatnonzero((q[:,1] > q[-1,1]-15) & (q[:,1] < q[-1,1]+60))
    turn = int(ids[np.argmin(q[ids,0])])
    start = 0 if inner else int(np.searchsorted(ar, max(0, ar[turn]-65)))
    t, p = h.resample(q[start:], .65)
    L = t[-1]
    turn_t = float(t[np.argmin(p[:,0])])
    target, w, kinds = h.source_centres(p,t,image<128,h.SPECS[name]['boxes'],g)
    w[w<.9] = 0
    rows = h.readings(name, level, image, p, g)
    columns = np.array([[r['x'],r['y']] for r in rows],float)
    cw = np.array([1.2 if r['kind']=='isolated_native_run_centre' else .4 for r in rows])
    j = int(np.argmin(p[:,0]))
    ct = np.interp(columns[:,0],p[j:,0],t[j:])
    a, m, b = g['flow_axis_slope'],g['outlet_shear'],g['outlet_intercept']
    # Use all readable columns in the final 35 px, rather than extrapolating
    # a local raster-induced slope into the obscured outlet-frame junction.
    sel = columns[:,0] >= columns[-1,0]-35
    last = columns[sel]
    xframe = m*last[-1,1]+b
    u = (xframe-last[:,0])/35
    z = last[:,1]-a*(last[:,0]-50)
    design = np.c_[np.ones(len(u)),u**2,u**3]
    coef = np.linalg.lstsq(design*cw[sel,None],z*cw[sel],rcond=None)[0]
    end_height = float(coef[0]+a*(xframe-50))
    end_residual = design@coef-z
    obs_t = np.r_[t,ct,L]
    obs = np.vstack([target, columns, [xframe,end_height]])
    weights = np.r_[w,cw,1.0]
    if inner:
        if name == 'Zhong' and level == 4.5:
            prior=json.loads((R/'results/temperature_outlet_recovery/extraction_manifest.json').read_text(encoding='utf8'))['digit_2_reconstructed_tail']
            start_height=float(prior['estimated_outlet'][1])
            start_kind='source_tangent_continuation_under_digit_2'
        else:
            use = (t>2)&(t<12)
            co = np.polyfit(p[use,0],p[use,1],1)
            start_height=float(np.polyval(co,m*p[0,1]+b))
            start_kind='local_source_lower_arm_tangent'
        obs_t=np.r_[obs_t,0]
        obs=np.vstack([obs,[m*start_height+b,start_height]])
        weights=np.r_[weights,1.5]
    else:
        start_height=None
        start_kind=None
    # Coarser controls suppress stair-step curvature changes; the native
    # observations still decide position. The whole turn is included.
    nodes = np.unique(np.r_[np.arange(16.,L-7,16.),
        np.arange(max(4.,turn_t-16),min(L-4,turn_t+16),5.)])
    k=np.r_[np.repeat(0.,4),nodes,np.repeat(L,4)]
    B=h.basis(obs_t,k)
    n=B.shape[1]
    grid=np.linspace(.001,L-.001,max(160,int(L*2)))
    D3=h.deriv(grid,k,order=3)*np.sqrt(L/len(grid))
    D2=h.deriv(grid,k,order=2)*np.sqrt(L/len(grid))
    b0=h.basis(np.array([0.]),k)[0]
    bn=h.basis(np.array([L]),k)[0]
    C=[]
    val=[]
    def scalar(bb,axis,value):
        row=np.zeros(2*n)
        row[axis*n:(axis+1)*n]=bb
        C.append(row)
        val.append(value)
    def frame(bb):
        C.append(np.r_[bb,-m*bb])
        val.append(b)
    frame(bn)
    dn=h.deriv(np.array([L-1e-6]),k,order=1)[0]
    C.append(np.r_[-a*dn,dn]);val.append(0.)
    # Do not prescribe zero curvature at the exit: it previously produced
    # a flat-looking plateau and concentrated the bend further upstream.
    if inner:
        frame(b0)
        for axis in [0,1]:
            scalar(h.deriv(np.array([1e-6]),k,order=2)[0],axis,0.)
    else:
        lo,hi=max(0,start-8),min(len(q),start+12)
        co0=np.polynomial.polynomial.polyfit(ar[lo:hi]-ar[start],q[lo:hi],3)
        for axis in [0,1]:
            scalar(b0,axis,q[start,axis])
            scalar(h.deriv(np.array([1e-6]),k,order=1)[0],axis,co0[1,axis])
            scalar(h.deriv(np.array([1e-6]),k,order=2)[0],axis,2*co0[2,axis])
    C=np.array(C);val=np.array(val)
    A=B*weights[:,None]
    rhs=obs*weights[:,None]
    # Head direction is read from the broader source span, with the final
    # few frame pixels excluded. Its slope must ease toward the outlet.
    sign=1. if np.polyfit(last[:,0],z,1,w=cw[sel])[0]>=0 else -1.
    gt=np.linspace(max(turn_t+18.,L-25.),L-1e-6,100)
    dx=np.interp(gt,t,np.gradient(p[:,0],t))
    ddx=np.interp(gt,t,np.gradient(np.gradient(p[:,0],t),t))
    first=h.deriv(gt,k,order=1)
    second=h.deriv(gt,k,order=2)
    # Linearised d2Z/dX2 with source-seed X, checked against the final spline.
    curveop=dx[:,None]*second-ddx[:,None]*first
    G=np.vstack([np.c_[-sign*a*first,sign*first],
                 np.c_[sign*a*curveop,-sign*curveop]])
    attempts=[]
    direct=np.r_[w>.9,cw>1,False,[False] if inner else []].astype(bool)
    for penalty in [1.e6,2.5e5,62500.,15625.,3906.25,976.5625,244.14,61.035,15.259]:
        H=A.T@A+penalty*D3.T@D3+(.02*penalty**.5)*D2.T@D2+np.eye(n)*1e-9
        HH=np.block([[H,np.zeros_like(H)],[np.zeros_like(H),H]])
        ff=np.r_[A.T@rhs[:,0],A.T@rhs[:,1]]
        sol,qp=h.qp_admm(HH,ff,G,np.zeros(len(G)),C,val)
        co=np.c_[sol[:n],sol[n:]]
        err=np.linalg.norm(B@co-obs,axis=1)
        tt=np.linspace(0,L,int(L*6)+1)
        curve=h.basis(tt,k)@co
        dt=h.deriv(tt[1:-1],k,order=1)@co
        signs=np.sign(dt[:,0][abs(dt[:,0])>.03])
        turns=int(np.sum(signs[1:]!=signs[:-1]))
        ce=err[len(t):len(t)+len(columns)]
        attempts.append(dict(penalty=penalty,max_direct=float(err[direct].max()),
            p95=float(np.quantile(err[direct],.95)),columns=float(ce.max()),turns=turns))
        if err[direct].max()>1.9 or np.quantile(err[direct],.95)>1.3 or ce.max()>1.8:continue
        if turns!=1 or np.linalg.norm(dt,axis=1).min()<.12:continue
        excess=curve[:,0]-m*curve[:,1]-b
        if excess.max()>.03:continue
        if inner and abs(curve[0,1]-start_height)>1.:continue
        f=dict(source_knots=k.tolist(),source_controls=co.tolist(),source_length=float(L),source_turn_t=turn_t,
            source_body_start_index=start,unchanged_body_prefix_points=start,whole_turn_in_fit=True,
            direct_source_max_pixels=float(err[direct].max()),direct_source_rms_pixels=float(np.sqrt(np.mean(err[direct]**2))),
            source_column_max_pixels=float(ce.max()),source_columns=rows,source_column_parameters=ct.tolist(),
            native_observations=obs.tolist(),observation_weights=weights.tolist(),observation_parameters=obs_t.tolist(),
            direct_observation_mask=direct.tolist(),source_frame_end_height_prior=end_height,
            frame_height_readable_window_pixels=35,source_endheight_model='quadratic/cubic in distance to frame, zero linear term',
            source_endheight_model_coefficients=coef.tolist(),source_endheight_fit_rms_pixels=float(np.sqrt(np.mean(end_residual**2))),
            source_frame_start_height_prior=start_height,source_start_prior_kind=start_kind,
            end_slope_prescribed=True,end_curvature_prescribed=False,horizontal_piece_attached=False,
            source_endpoint_count=2 if inner else 1,user_requested_outlet_normal_condition=True,
            head_monotone_sign=sign,head_monotone_start_t=float(gt[0]),easing_curvature_constrained=True,
            equality_max=float(np.max(abs(C@sol-val))),frame_excess_max=float(excess.max()),
            penalty=penalty,fairing_derivative_order=3,x_direction_changes=turns,source_join=q[start].tolist(),
            inherited_frame_endpoints_not_position_targets=True,computed_field_used=False,qp=qp,fit_attempts=attempts)
        return np.vstack([q[:start],curve]),f
    raise RuntimeError(('source corridor fit failed',name,level,attempts))


if __name__=='__main__':
    h.BASE=BASE
    h.OUT=OUT
    h.ORTHOGONAL_HEAD=True
    h.DIAGNOSTIC_NAME='temperature_outlet_source_corridor_overlay.png'
    h.fit_whole=refit
    h.main()
