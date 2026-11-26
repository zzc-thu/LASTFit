"""Diagnose registration and full contour positions without changing any trace.

Figure contract: isolate coordinate calibration, level pairing, tracing changes
and source-relative-wall differences. Existing Python/Matplotlib workflow;
image-plus-quantitative diagnostic. All candidate maps use geometry alone.
Do not optimise any source map or curve against the computed field.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from crossvalidate_temperature_panels import physical
from review_blue_outlet_on_source import deriv
from extract_temperature_full_reference import basis

OUT=R/'results/temperature_registration_diagnosis'
FIG=R/'figures_new/short_completion'
CURRENT=R/'results/temperature_outlet_source_corridor'
SOURCE=R/'inputs/reference_comparison/zhong1998_figure16.png'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def groups(v):
    ids=np.flatnonzero(v)
    return [q for q in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(q)]

def features(im,name):
    upper=name=='Kopriva'
    outlet=[]
    for y in range(15,365) if upper else range(970,1240):
        rr=groups(im[y,340:375]<128) if upper else groups(im[y,:348]<128)
        if not rr:continue
        q=rr[-1]+(340 if upper else 0)
        if 2<=len(q)<=6 if upper else 3<=len(q)<=7:
            outlet.append([float(q.mean()),float(y)])
    outlet=np.array(outlet)
    m,b=np.polyfit(outlet[:,1],outlet[:,0],1)
    axis=[]
    for x in range(10,93):
        yy=np.flatnonzero(im[635:647,x]<128)+635
        if 2<=len(yy)<=6 and np.all(np.diff(yy)==1):axis.append([x,float(yy.mean())])
    axis=np.array(axis)
    wall=[]
    for x in range(175,356) if upper else range(170,341):
        rr=groups(im[300:633,x]<128) if upper else groups(im[645:900,x]<128)
        if not rr:continue
        q=rr[-1]+300 if upper else rr[0]+645
        # Reproduce prior source selection first; the clean-centre-only
        # alternatives below exclude the inward-edge offset model entirely.
        ny=(640-q.mean())/245 if upper else (q.mean()-640)/230
        if (2<=len(q)*ny<=6) if upper else (3.5<=len(q)*ny<=6.5):
            wall.append([x,float(q.mean()),float((len(q)-1)*ny/2)])
    return dict(outlet=outlet,axis=axis,wall=np.array(wall),m=float(m),b=float(b))

def dist(points,p,m,b):
    rx,ry,a,c=p
    x,y=points.T
    u=(x-m*y-b)/rx
    v=(c+a*(x-50)-y)/ry
    rad=np.hypot(u,v)
    gx=(u/rx+v*a/ry)/rad
    gy=(-u*m/rx-v/ry)/rad
    return (rad-1)/np.hypot(gx,gy)

def centre_fit(f,start,selector):
    wall=f['wall'][selector,:2];axis=f['axis'];m,b=f['m'],f['b']
    def residual(p):return np.r_[dist(wall,p,m,b),(p[3]+p[2]*(axis[:,0]-50)-axis[:,1])/.5]
    p=start.copy()
    for _ in range(45):
        y=residual(p);cols=[]
        for j,step in enumerate([.001,.001,1e-6,.001]):
            pp=p.copy();pp[j]+=step;cols.append((residual(pp)-y)/step)
        delta=np.linalg.lstsq(np.array(cols).T,-y,rcond=None)[0]
        for scale in [1,.5,.25,.125,.0625]:
            pp=p+scale*delta
            if np.mean(residual(pp)**2)<np.mean(y**2):p=pp;break
        else:break
        if np.linalg.norm(delta)<1e-8:break
    return dict(flow_axis_pixel_y=float(p[3]),flow_axis_pixel_x_reference=50.,flow_axis_slope=float(p[2]),
        outlet_shear=m,outlet_intercept=b,x_pixels_per_radius=float(p[0]),y_pixels_per_radius=float(p[1])),p

def native_map(g,name):
    if name!='Kopriva':return dict(g)
    return dict(g,flow_axis_pixel_y=1280-g['flow_axis_pixel_y'],flow_axis_slope=-g['flow_axis_slope'],
        outlet_shear=-g['outlet_shear'],outlet_intercept=g['outlet_intercept']+1280*g['outlet_shear'])

def reflected_map(g,name):return native_map(g,name)  # reflection is involutive

def inverse(xy,g):
    rx,ry=g['x_pixels_per_radius'],g['y_pixels_per_radius']
    m,a=g['outlet_shear'],g['flow_axis_slope']
    z=np.c_[rx*(xy[:,0]-1)+g['outlet_intercept'],ry*xy[:,1]-g['flow_axis_pixel_y']+50*a]
    return np.linalg.solve(np.array([[1.,-m],[a,-1.]]),z.T).T

def radial_crossing(p,theta):
    # Wall normal ray from cylinder centre (1,0). Keep separate intersections,
    # so a near-wall return cannot be mistaken for the outer contour branch.
    angle=np.arctan2(-p[:,1],1-p[:,0])
    radius=np.hypot(p[:,0]-1,p[:,1])
    hits=[]
    for i in np.flatnonzero((angle[:-1]-theta)*(angle[1:]-theta)<=0):
        den=angle[i+1]-angle[i]
        if abs(den)<1e-12:continue
        u=(theta-angle[i])/den
        hits.append(float(radius[i]+u*(radius[i+1]-radius[i])))
    return sorted(hits)

def on_head_at_x(r,coords,g,x):
    f=r['fit'];k=np.array(f['source_knots']);co=np.array(f['source_controls'])
    tt=np.linspace(f['source_turn_t']+2,f['source_length'],2500)
    points=physical(basis(tt,k)@co,g)
    good=np.r_[True,np.diff(points[:,0])>1e-10]
    points=points[good]
    if x<points[:,0].min() or x>points[:,0].max()+1e-8:return None
    return float(np.interp(x,points[:,0],points[:,1]))

def main():
    OUT.mkdir(exist_ok=True)
    im=np.array(Image.open(SOURCE).convert('L'))
    meta=json.loads((CURRENT/'crossvalidation.json').read_text(encoding='utf8'))
    original=json.loads((R/'results/temperature_crossvalidation/crossvalidation.json').read_text(encoding='utf8'))
    guards={str(SOURCE.relative_to(R)):sha(SOURCE),
        'cpc_new_CPCstyle_CPC_v4.tex':sha(R/'cpc_new_CPCstyle_CPC_v4.tex'),
        'output/pdf/manuscript_v4_reused_results.pdf':sha(R/'output/pdf/manuscript_v4_reused_results.pdf'),
        'results/available_restart_audit/circular_cylinder_midspan.npz':sha(R/'results/available_restart_audit/circular_cylinder_midspan.npz')}
    report=dict(status='DIAGNOSTIC_NOT_A_CALIBRATION_UPDATE',geometry={},level_pairing={},source_position_rows=[],radial_comparison=[],
        printed_label_checks=[],direct_column_comparison=[],
        map_sensitivity=[],frozen_sha256=guards,no_source_traces_modified=True,no_paper_modified=True,
        no_CFD_target_used_in_geometry_fit=True,production_runs_launched=False)
    sets={};feats={};maps={};variants={}
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration'];ng=native_map(g,name)
        p0=np.array([ng['x_pixels_per_radius'],ng['y_pixels_per_radius'],ng['flow_axis_slope'],ng['flow_axis_pixel_y']])
        f=features(im,name);feats[name]=f;maps[name]=g
        z=np.load(R/panel['native_source_file']);sets[name]={k:z[k] for k in z.files}
        rr=dist(f['wall'][:,:2],p0,f['m'],f['b'])
        variants[name]={}
        candidates=[]
        selections=dict(all_clear_centres=np.ones(len(f['wall']),bool),
            upstream_centres=f['wall'][:,0]<=270,downstream_centres=f['wall'][:,0]>=235,
            even_columns=(f['wall'][:,0].astype(int)%2)==0,odd_columns=(f['wall'][:,0].astype(int)%2)==1)
        for label,sel in selections.items():
            candidate,pp=centre_fit(f,p0,sel)
            cand=reflected_map(candidate,name);variants[name][label]=cand
            hold=~sel if (~sel).any() else sel
            er=dist(f['wall'][hold,:2],pp,f['m'],f['b'])
            allrms=float(np.sqrt(np.mean(dist(f['wall'][:,:2],pp,f['m'],f['b'])**2)))
            holdrms=float(np.sqrt(np.mean(er**2)))
            candidates.append(dict(name=label,registration=cand,wall_points_fitted=int(sel.sum()),
                heldout_wall_rms_px=float(np.sqrt(np.mean(er**2))),
                all_clear_wall_rms_px=allrms,accepted_for_sensitivity_summary=holdrms<=.6 and allrms<=.6))
        # Current inverse map and upper-image reflection must agree pointwise.
        allp=np.vstack(list(sets[name].values()))
        roundtrip=float(np.max(np.linalg.norm(inverse(physical(allp,g),g)-allp,axis=1)))
        assert roundtrip<1e-9
        if name=='Kopriva':
            raw=allp.copy();raw[:,1]=1280-raw[:,1]
            reflected=physical(allp,g);native=physical(raw,ng);native[:,1]*=-1
            reflection_error=float(np.max(abs(reflected-native)))
            assert reflection_error<1e-12
        else:reflection_error=0.
        phi=np.linspace(.2,np.pi/2,200)
        xy=np.c_[1-np.cos(phi),-np.sin(phi)]
        pix=inverse(xy,g)
        if name=='Kopriva':pix[:,1]=1280-pix[:,1]
        np.savez_compressed(OUT/(name.lower()+'_geometry_features.npz'),**{k:v for k,v in f.items() if isinstance(v,np.ndarray)},model_wall=pix)
        report['geometry'][name]=dict(existing_registration=g,current_wall_rms_px=float(np.sqrt(np.mean(rr**2))),
            source_wall_points=len(f['wall']),flow_axis_points=len(f['axis']),outlet_points=len(f['outlet']),
            inverse_roundtrip_max_px=roundtrip,reflection_error=reflection_error,geometry_only_candidate_maps=candidates)
        # Match signatures and verify that existing level allocation has not
        # been altered in the later smoothing pipeline.
        allocation=panel['branch_assignment'];old_alloc=original['panels'][name]['branch_assignment']
        assert allocation==old_alloc
        sig=sorted((e['level'],e['branch']) for e in allocation.values())
        report['level_pairing'][name]=dict(signatures=sig,unchanged_since_first_crosscheck=True,
            numerical_levels=sorted(set(e['level'] for e in allocation.values())),
            returns=[dict(component=k,**e) for k,e in allocation.items() if e['branch']=='inner_return'])
        for r in meta['whole_outlet_repairs']:
            if r['reference']!=name:continue
            f1=r['fit'];q=sets[name][r['component']];q=q[::-1] if r['reverse'] else q
            for x in [.6,.7,.8,.9,.95,1.]:
                y=on_head_at_x(r,None,g,x)
                if y is None:continue
                report['source_position_rows'].append(dict(reference=name,level=r['level'],station_x_over_R=x,
                    head_y_over_R=y,wall_y_over_R=-float(np.sqrt(max(0,1-(1-x)**2))),
                    distance_below_wall_R=-y-float(np.sqrt(max(0,1-(1-x)**2)))))
            for label,cand in variants[name].items():
                delta=physical(q,cand)-physical(q,g)
                near=(physical(q,g)[:,0]>.8)&(physical(q,g)[:,1]>-1.3)
                report['map_sensitivity'].append(dict(reference=name,level=r['level'],alternative_map=label,
                    max_whole_component_change_R=float(np.linalg.norm(delta,axis=1).max()),
                    max_near_outlet_y_change_R=float(abs(delta[near,1]).max())))
        # Compare outermost radial crossings over the full shock-facing arc,
        # excluding inherited near-wall cross-panel imputation by using the
        # original native vectors, not the later repaired near-wall stage.
    assert report['level_pairing']['Kopriva']['signatures']==report['level_pairing']['Zhong']['signatures']
    # Independent level anchors: literal decimal labels in the upper panel;
    # lower glyphs 5,4,3,2 have the values given by the printed source legend.
    label_points=dict(Kopriva=[(7.,85,796),(6.,146,946),(5.,260,1094)],
        Zhong=[(5.25,289,970),(5.,332,1016),(4.75,313,884),(4.5,338,920)])
    for name,anchors in label_points.items():
        panel=original['panels'][name];z=np.load(R/panel['native_source_file'])
        for value,x,y in anchors:
            ranking=sorted((float(np.linalg.norm(z[k]-[x,y],axis=1).min()),k) for k in z.files)
            best=panel['branch_assignment'][ranking[0][1]]
            assert best['level']==value,(name,value,best)
            report['printed_label_checks'].append(dict(reference=name,printed_value=value,
                glyph_region_anchor_pixel=[x,y],nearest_component=ranking[0][1],assigned_level=best['level'],
                distance_to_own_contour_px=ranking[0][0],distance_to_next_contour_px=ranking[1][0],
                glyph_is_not_sampled_as_contour=True))
    def direct_y(name,level,x,strict=True):
        rep=next(v for v in meta['whole_outlet_repairs'] if v['reference']==name and v['level']==level)
        rows=rep['fit']['source_columns']
        rows=[v for v in rows if not strict or v['kind']=='isolated_native_run_centre']
        if len(rows)<2:return None
        p=physical(np.array([[v['x'],v['y']] for v in rows],float),maps[name])
        order=np.argsort(p[:,0]);p=p[order];rows=[rows[j] for j in order]
        right=int(np.searchsorted(p[:,0],x))
        if right==0 or right==len(p):return None
        left=right-1
        if p[right,0]-p[left,0]>.025:return None
        yy=float(np.interp(x,p[:,0],p[:,1]))
        repfit=on_head_at_x(rep,None,maps[name],x)
        return dict(y=yy,native_column_pair=[[rows[j]['x'],rows[j]['y']] for j in [left,right]],
            support_kinds=[rows[j]['kind'] for j in [left,right]],station_interpolation_span_R=float(p[right,0]-p[left,0]),
            current_spline_minus_direct_y_R=None if repfit is None else repfit-yy)
    for strict in [True,False]:
        for level in [5.25,5.,4.75,4.5]:
            for x in [.85,.9,.95,.97]:
                upper=direct_y('Kopriva',level,x,strict);lower=direct_y('Zhong',level,x,strict)
                if upper is None or lower is None:continue
                report['direct_column_comparison'].append(dict(level=level,station_x_over_R=x,
                    isolated_centres_only=strict,kopriva=upper,zhong=lower,
                    lower_minus_upper_y_R=lower['y']-upper['y']))
    current_common=np.load(CURRENT/'reference_curves_common_coordinates.npz')
    first_common=np.load(R/'results/temperature_crossvalidation/reference_curves_common_coordinates.npz')
    for stage,data in [('original_digitisation',first_common),('current_preview',current_common)]:
        for level in np.arange(4.25,7.251,.25):
            key=f'_T{level:.2f}_shock_facing'
            for theta in [15,30,45,60,70,75,80,85,88]:
                ra=radial_crossing(data['Kopriva'+key],np.radians(theta))
                rb=radial_crossing(data['Zhong'+key],np.radians(theta))
                if ra and rb:
                    report['radial_comparison'].append(dict(stage=stage,level=float(level),theta_deg=theta,
                        kopriva_outer_radius_R=ra[-1],zhong_outer_radius_R=rb[-1],
                        lower_minus_upper_radius_R=rb[-1]-ra[-1],upper_crossings=len(ra),lower_crossings=len(rb)))
    # Read the computed outlet profile only AFTER geometry candidates are
    # final. This diagnostic read has no effect on source map/trace fitting.
    field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    y=field['Y'][0];T=field['T'][0]
    fieldheads=[]
    for level in [5.25,5.,4.75,4.5]:
        hit=[]
        for j in np.flatnonzero((T[:-1]-level)*(T[1:]-level)<=0):
            hit.append(float(y[j]+(level-T[j])/(T[j+1]-T[j])*(y[j+1]-y[j])))
        fieldheads.append(dict(level=level,computed_outlet_crossings_y_over_R=sorted(hit)))
    report['computed_outlet_profile']=dict(wall_T_over_Tinf=float(T[0]),crossings=fieldheads,
        interpolation='linear interpolation between unchanged outlet nodes, for diagnosis only')
    # A shared-radius counterfactual is a diagnostic, not a correction. Its
    # wall error shows whether forcing one scale is geometrically defensible.
    sharedry=np.mean([g['y_pixels_per_radius'] for g in maps.values()])
    report['shared_radius_counterfactual']=[]
    for name,g in maps.items():
        gg=dict(native_map(g,name),y_pixels_per_radius=float(sharedry))
        p=np.array([gg['x_pixels_per_radius'],gg['y_pixels_per_radius'],gg['flow_axis_slope'],gg['flow_axis_pixel_y']])
        f=feats[name];er=dist(f['wall'][:,:2],p,f['m'],f['b'])
        report['shared_radius_counterfactual'].append(dict(reference=name,shared_y_radius_px=float(sharedry),
            wall_rms_px=float(np.sqrt(np.mean(er**2))),wall_max_px=float(abs(er).max())))
    (OUT/'diagnosis.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    for key in ['source_position_rows','radial_comparison','map_sensitivity']:
        with (OUT/(key+'.csv')).open('w',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(report[key][0]));w.writeheader();w.writerows(report[key])
    summary=dict(wall_rms_px={n:v['current_wall_rms_px'] for n,v in report['geometry'].items()},
        printed_labels_verified=len(report['printed_label_checks']),
        direct_column_differences=[dict(level=x['level'],x=x['station_x_over_R'],gap_R=x['lower_minus_upper_y_R'])
            for x in report['direct_column_comparison'] if x['isolated_centres_only']],
        forced_shared_radius_wall_rms_px=[x['wall_rms_px'] for x in report['shared_radius_counterfactual']])
    print(json.dumps(summary,ensure_ascii=False,indent=2))
    plot(report,meta,im,sets,feats,maps,variants)
    for path,value in guards.items():assert sha(R/path)==value

def plot(report,meta,im,sets,feats,maps,variants):
    plt.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'stix','pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axs=plt.subplots(2,2,figsize=(10,7.5),constrained_layout=True)
    for row,name in enumerate(['Kopriva','Zhong']):
        g=maps[name];f=feats[name];ng=native_map(g,name)
        p0=np.array([ng['x_pixels_per_radius'],ng['y_pixels_per_radius'],ng['flow_axis_slope'],ng['flow_axis_pixel_y']])
        for col in [0,1]:
            ax=axs[row,col]
            if col==0:
                ax.imshow(im,cmap='gray',interpolation='nearest')
                xy=np.c_[1-np.cos(np.linspace(.35,np.pi/2,300)),-np.sin(np.linspace(.35,np.pi/2,300))]
                pix=inverse(xy,g)
                if name=='Kopriva':pix[:,1]=1280-pix[:,1]
                ax.plot(pix[:,0],pix[:,1],color='#00a3dc',lw=.85,label='Existing calibrated wall')
                ax.scatter(f['wall'][:,0],f['wall'][:,1],s=4,color='#ea9300',label='Clear wall-stroke centres')
                ax.set_xlim(170,363 if name=='Kopriva' else 349)
                ax.set_ylim((480,380) if name=='Kopriva' else (900,780));ax.set_aspect('equal')
                ax.set_title(name+': wall calibration on original pixels')
                ax.legend(fontsize=8,loc='lower left')
            else:
                er=dist(f['wall'][:,:2],p0,f['m'],f['b'])
                ax.scatter(f['wall'][:,0],er,s=7,color='#185ac8',label='Existing calibration')
                alt=variants[name]['all_clear_centres'];p=np.array([alt['x_pixels_per_radius'],alt['y_pixels_per_radius'],native_map(alt,name)['flow_axis_slope'],native_map(alt,name)['flow_axis_pixel_y']])
                ax.plot(f['wall'][:,0],dist(f['wall'][:,:2],p,f['m'],f['b']),color='#14836d',lw=.7,label='Clear-centre-only refit')
                ax.axhline(0,color='gray',lw=.6);ax.set_xlabel('Native image x (pixels)');ax.set_ylabel('Signed wall residual (pixels)')
                ax.set_ylim(-2,2);ax.set_title(name+': residual over the wall');ax.legend(fontsize=8)
    fig.savefig(FIG/'temperature_registration_geometry_diagnosis.png',dpi=230,bbox_inches='tight',pad_inches=.08);plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4.1),constrained_layout=True)
    for level,color in zip([5.25,5.,4.75,4.5],['#333333','#185ac8','#14836d','#a65a00']):
        a=[x for x in report['source_position_rows'] if x['reference']=='Kopriva' and x['level']==level]
        b=[x for x in report['source_position_rows'] if x['reference']=='Zhong' and x['level']==level]
        aa={x['station_x_over_R']:x for x in a};bb={x['station_x_over_R']:x for x in b}
        stations=sorted(aa.keys()&bb.keys())
        axs[0].plot(stations,[bb[x]['head_y_over_R']-aa[x]['head_y_over_R'] for x in stations],marker='o',ms=3,lw=1,color=color,label=f'{level:.2f}')
    axs[0].axhline(0,color='gray',lw=.6);axs[0].set_xlabel(r'$(x-x_n)/R$');axs[0].set_ylabel(r'$y_{Zhong}/R-y_{Kopriva}/R$')
    axs[0].set_title('Head-position difference along the whole outlet arm');axs[0].legend(title=r'$T/T_\infty$',fontsize=8)
    for name,style,color in [('Kopriva','--','#185ac8'),('Zhong','-.','#14836d')]:
        levels=[];values=[];lo=[];hi=[]
        for level in [5.25,5.,4.75,4.5]:
            row=next(x for x in report['source_position_rows'] if x['reference']==name and x['level']==level and x['station_x_over_R']==1.)
            levels.append(level);values.append(-row['head_y_over_R']-1)
            accepted={v['name'] for v in report['geometry'][name]['geometry_only_candidate_maps'] if v['accepted_for_sensitivity_summary']}
            sensitivity=max(x['max_near_outlet_y_change_R'] for x in report['map_sensitivity'] if x['reference']==name and x['level']==level and x['alternative_map'] in accepted)
            lo.append(sensitivity);hi.append(sensitivity)
        axs[1].errorbar(levels,values,yerr=[lo,hi],ls=style,color=color,marker='o',ms=3,lw=1,capsize=3,label=name)
    vals=[]
    for row in report['computed_outlet_profile']['crossings']:
        vals.append(-max(row['computed_outlet_crossings_y_over_R'])-1)
    axs[1].plot([5.25,5.,4.75,4.5],vals,color='#ce3b30',lw=1,marker='o',ms=3,label='Present (unchanged nodes)')
    axs[1].set_xlabel(r'$T/T_\infty$');axs[1].set_ylabel('First outlet crossing: distance below wall / R')
    axs[1].set_title('Whiskers: geometry-fit sensitivity only');axs[1].legend(fontsize=8)
    for ax in axs:ax.tick_params(direction='in',top=True,right=True)
    for ext in ['png','pdf','svg']:fig.savefig(FIG/f'temperature_registration_position_diagnosis.{ext}',dpi=230,bbox_inches='tight',pad_inches=.08)
    plt.close(fig)

if __name__=='__main__':main()
