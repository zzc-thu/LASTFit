"""Repair a source contour traced into the solid, without using CFD targets.

Contract: preserve level identity and clear source coordinates. In each source
panel independently, use the own 5.75 contour and the first clearly separated
5.50 stroke to reconstruct the merged near-wall prefix. Label this inference;
it is not an additional independent measurement. Python/Matplotlib only.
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
from crossvalidate_temperature_panels import physical,topology
from review_temperature_whole_nearwall import orient,early_monotone,polar,native,xy_of
from smooth_reference_outlet_curves import resample,source_centres,SPECS
from refine_temperature_two_local_regions import subdivide,plot

BASE=R/'results/temperature_two_local_regions'
OUT=R/'results/temperature_wall_intrusion_repaired'
FIG=R/'figures_new/short_completion'
TAG='wall_intrusion_repaired'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def repair(q,neighbour,image,g,name):
    ph,rr=early_monotone(physical(q,g))
    p75,r75=early_monotone(physical(neighbour,g))
    xy=physical(q,g);angle,radius=polar(xy)
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
    # Six native pixels separate the contour centre from the wall model.
    # This exceeds the two half-strokes plus raster registration noise.
    stop=min(int(np.searchsorted(arc,100)),int(np.argmax(angle)))
    t,seed=resample(q[:stop+1],.5)
    centres,w,kinds=source_centres(seed,t,image<128,SPECS[name]['boxes'],g)
    op,orr=polar(physical(centres,g))
    good=(w>.9)&((orr-1)*g['y_pixels_per_radius']>=6)&(op>p75[0])&(op<p75[-1]-1)
    hits=np.flatnonzero(good);assert len(hits)>10,(name,len(hits))
    first=int(hits[0]);calibration=good&(t>=t[first])&(t<=t[first]+6.)
    assert calibration.sum()>=6,(name,int(calibration.sum()))
    own_gap=orr[calibration]-1
    neighbour_gap=np.interp(op[calibration],p75,r75)-1
    ratios=own_gap/neighbour_gap
    fraction=float(np.median(ratios))
    assert .1<fraction<.8,(name,fraction)
    clear_angle=float(op[first])
    join_angle_target=clear_angle+3.
    end=int(np.argmax(angle))
    ids=np.flatnonzero((np.arange(len(q))<=end)&(angle>=join_angle_target))
    assert len(ids)
    join=int(ids[0]);join_angle=float(angle[join])
    start_angle=float(p75[0])
    grid=np.linspace(start_angle,join_angle,max(200,int((join_angle-start_angle)*60)))
    template=1+fraction*(np.interp(grid,p75,r75)-1)
    own=np.interp(grid,ph,rr)
    blend=np.clip((grid-clear_angle)/(join_angle-clear_angle),0,1)
    blend=blend**3*(10-15*blend+6*blend**2)
    rad=template*(1-blend)+own*blend
    assert rad.min()>1.001
    assert np.max(rad-np.interp(grid,p75,r75))<-.001
    curve=native(xy_of(grid,rad),g)
    curve[-1]=q[join]
    result=np.vstack([curve[:-1],q[join:]])
    checkobs=good&(op>=clear_angle)&(op<=join_angle)
    predicted=native(xy_of(op[checkobs],np.interp(op[checkobs],grid,rad)),g)
    error=np.linalg.norm(predicted-centres[checkobs],axis=1)
    assert error.max()<1.8,(name,float(error.max()))
    record=dict(method='Own-source adjacent-level radial-gap continuation, with a quintic transition to clear own-source 5.50 data.',
        neighbour_level=5.75,source_wall_clearance_threshold_px=6.,source_ratio_calibration_window_px=6.,
        source_ratio_values=ratios.tolist(),source_gap_fraction=fraction,
        calibration_native_centres=centres[calibration].tolist(),clear_angle_deg=clear_angle,
        reconstruction_start_angle_deg=start_angle,unchanged_body_join_angle_deg=join_angle,
        unchanged_body_start_index=join,old_min_radius_over_R=float(radius.min()),
        new_min_radius_over_R=float(np.min(np.hypot(physical(result,g)[:,0]-1,physical(result,g)[:,1]))),
        source_visible_transition_max_px=float(error.max()),source_visible_transition_rms_px=float(np.sqrt(np.mean(error**2))),
        visible_transition_native_centres=centres[checkobs].tolist(),fitted_transition_native_points=predicted.tolist(),
        inferred_not_independently_measured=True,CFD_data_used=False,other_reference_panel_used=False,
        physical_angles_deg=grid.tolist(),reconstructed_radius_over_R=rad.tolist(),
        original_source_prefix=q[:join+1].tolist(),new_source_prefix=curve.tolist(),
        original_body_join=q[join].tolist())
    return result,record

def fit_references():
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    repairs=[];sets={};common={}
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration'];z=np.load(R/panel['native_source_file'])
        paths={k:z[k].copy() for k in z.files}
        key=next(k for k,e in panel['branch_assignment'].items() if e['level']==5.5 and e['branch']=='shock_facing')
        other=next(k for k,e in panel['branch_assignment'].items() if e['level']==5.75 and e['branch']=='shock_facing')
        q,reverse=orient(paths[key],g);neighbour,_=orient(paths[other],g)
        image=np.array(Image.open(R/SPECS[name]['image']).convert('L'))
        new,rec=repair(q,neighbour,image,g,name)
        paths[key]=new[::-1] if reverse else new
        topo=topology(paths,g);assert topo['passed'],(name,topo)
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        panel.update(native_source_file=str(file.relative_to(R)),source_vectors_sha256=sha(file),topology=topo)
        repairs.append(dict(reference=name,component=key,level=5.5,reverse=bool(reverse),fit=rec))
        sets[name]=paths
        for k,p in paths.items():
            e=panel['branch_assignment'][k];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,g)
        print(name,'5.50 minimum radius',rec['old_min_radius_over_R'],'->',rec['new_min_radius_over_R'],
            'source fraction',rec['source_gap_fraction'],'transition error',rec['source_visible_transition_max_px'],flush=True)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    meta.update(parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),wall_intrusion_repairs=repairs,
        reconstructed_wall_prefix_not_independent_validation=True,paper_replaced=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    with (BASE/'reference_curves_common_coordinates.csv').open(encoding='utf8',newline='') as f:old=list(csv.DictReader(f))
    support={}
    for r in old:support.setdefault((r['reference'],r['component']),[]).append(r['support_kind'])
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind'])
        for name,paths in sets.items():
            panel=meta['panels'][name];g=panel['independent_geometry_registration']
            for k,p in paths.items():
                e=panel['branch_assignment'][k];xy=physical(p,g);ph,_=polar(xy)
                rec=next((x for x in repairs if x['reference']==name and x['component']==k),None)
                for j,(a,b) in enumerate(zip(p,xy)):
                    if rec is None:kind=support[name,k][j]
                    elif ph[j]<rec['fit']['clear_angle_deg']:kind='same_source_adjacent_level_reconstruction'
                    elif ph[j]<=rec['fit']['unchanged_body_join_angle_deg']:kind='same_source_visible_transition'
                    else:kind='parent_source_trace'
                    w.writerow([name,k,e['level'],e['branch'],j,*a,*b,kind])
    return meta,sets,common

def source_diagnostic(meta):
    image=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    fig,axs=plt.subplots(2,3,figsize=(10.5,6.2),constrained_layout=True)
    for row,r in enumerate(meta['wall_intrusion_repairs']):
        f=r['fit'];name=r['reference'];g=meta['panels'][name]['independent_geometry_registration']
        old=np.array(f['original_source_prefix']);new=np.array(f['new_source_prefix'])
        y=1280-new[:,1] if name=='Kopriva' else new[:,1]
        x0,x1=new[:,0].min()-5,new[:,0].max()+5;y0,y1=y.min()-5,y.max()+5
        for col in range(3):
            ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
            if col:
                p=old if col==1 else new
                ax.plot(p[:,0],1280-p[:,1] if name=='Kopriva' else p[:,1],color='#e99300' if col==1 else '#00a5d5',lw=.9)
            ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(name+': '+['original pixels','old 5.50 prefix','source-based reconstruction'][col],fontsize=9)
    fig.savefig(FIG/'temperature_T550_solid_intrusion_source_check.png',dpi=240,bbox_inches='tight',pad_inches=.08);plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    guard=json.loads((BASE/'checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for p,v in guard.items():assert sha(R/p)==v
    meta,sets,common=fit_references()
    source_diagnostic(meta)
    # Reference reconstruction is complete before any computed field is read.
    field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    fine={k:subdivide(field[k],16) for k in ['X','Y','T']}
    plot(fine,common,tag=TAG)
    for p,v in guard.items():assert sha(R/p)==v
    (OUT/'checks.json').write_text(json.dumps(dict(status='AWAITING_VISUAL_QA',source_and_paper_sha256=guard,
        no_CFD_used_for_reference_repair=True,no_cross_panel_template_used_for_this_repair=True,
        invalid_wall_prefix_replaced=True,inferred_prefix_not_independent_measurement=True,
        paper_replaced=False,production_runs_launched=False),ensure_ascii=False,indent=2),encoding='utf8')
    print('Solid-intrusion repair preview exported.',flush=True)

if __name__=='__main__':main()
