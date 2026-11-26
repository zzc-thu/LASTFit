"""Source-supported 4.25 shock-entry correction and exact-node cell subdivision.

Scientific contract: improve source tracing and contour rendering, not force
method agreement. Python/Matplotlib quantitative comparison + source overlays.
Reference fitting finishes before the unchanged computed field is loaded.
No production solves, manuscript edits, or hidden temperature rescaling.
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
from matplotlib.lines import Line2D
from crossvalidate_temperature_panels import physical,topology
from smooth_reference_outlet_curves import SPECS,resample
from refine_temperature_source_transitions import smooth_end
from review_temperature_wall_and_shock import shock_points
from extract_temperature_full_reference import basis
from pointwise_plot_style import apply,COLORS

BASE=R/'results/temperature_outlet_source_corridor'
OUT=R/'results/temperature_two_local_regions'
FIG=R/'figures_new/short_completion'
LEVELS=np.arange(4.25,7.501,.25)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def subdivide(a,factor):
    """Tensor bilinear subdivision: original nodes exact, no extra smoothing."""
    def along(v,axis):
        v=np.moveaxis(v,axis,0);n=len(v)
        lo=np.r_[np.repeat(np.arange(n-1),factor),n-1]
        frac=np.r_[np.tile(np.arange(factor)/factor,n-1),0.]
        hi=np.minimum(lo+1,n-1)
        shape=(len(frac),)+(1,)*(v.ndim-1)
        vv=v[lo]*(1-frac.reshape(shape))+v[hi]*frac.reshape(shape)
        return np.moveaxis(vv,0,axis)
    b=along(along(a,0),1)
    assert np.array_equal(b[::factor,::factor],a)
    assert b.min()>=a.min()-1e-12 and b.max()<=a.max()+1e-12
    return b

def reference_stage():
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    repairs=[];sets={};common={}
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration'];z=np.load(R/panel['native_source_file'])
        paths={k:z[k].copy() for k in z.files}
        image=np.array(Image.open(R/SPECS[name]['image']).convert('L'))
        for key,e in panel['branch_assignment'].items():
            if e['branch']!='shock_facing' or e['level']!=4.25:continue
            p=paths[key];reverse=bool(p[0,0]>p[-1,0]);q=p[::-1] if reverse else p
            sp=shock_points(image);loc=sp[abs(sp[:,0]-q[0,1])<25]
            assert len(loc)>12
            cc=np.polyfit(loc[:,0]-q[0,1],loc[:,1],2)
            boundary=[float(cc[1]),float(cc[2]-cc[1]*q[0,1])]
            new,fit=smooth_end(q,image,g,SPECS[name]['boxes'],length=42.,boundary=boundary)
            last=fit['unchanged_body_start'];t,seed=resample(q[:last+1],.5)
            obs=np.array(fit['native_observations']);w=np.array(fit['observation_weights'])>.9
            before=np.linalg.norm(seed-obs,axis=1)[w]
            predicted=basis(t,np.array(fit['source_knots']))@np.array(fit['source_controls'])
            after=np.linalg.norm(predicted-obs,axis=1)[w]
            assert np.sqrt(np.mean(after**2))<np.sqrt(np.mean(before**2))
            assert np.array_equal(new[-len(q[last:]):],q[last:])
            assert abs(new[0,0]-boundary[0]*new[0,1]-boundary[1])<1e-7
            paths[key]=new[::-1] if reverse else new
            repairs.append(dict(reference=name,component=key,level=4.25,reverse=reverse,
                fit=fit,old_source_rms_px=float(np.sqrt(np.mean(before**2))),new_source_rms_px=float(np.sqrt(np.mean(after**2))),
                old_source_max_px=float(before.max()),new_source_max_px=float(after.max()),
                target_is_own_source_shock_not_computed_shock=True,computed_field_used=False,
                source_shock_points=loc.tolist(),native_before=q.tolist(),native_after=new.tolist()))
            print(name,'4.25 source RMS',float(np.sqrt(np.mean(before**2))),'->',float(np.sqrt(np.mean(after**2))),flush=True)
        check=topology(paths,g);assert check['passed'],(name,check)
        file=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(file,**paths)
        panel.update(native_source_file=str(file.relative_to(R)),source_vectors_sha256=sha(file),topology=check)
        sets[name]=paths
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,g)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    meta.update(parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),local_425_repairs=repairs,
        paper_replaced=False,computed_field_used_for_reference_fit=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    with (BASE/'reference_curves_common_coordinates.csv').open(encoding='utf8',newline='') as f:previous=list(csv.DictReader(f))
    oldsupport={}
    for row in previous:oldsupport.setdefault((row['reference'],row['component']),[]).append(row['support_kind'])
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind'])
        for name,paths in sets.items():
            panel=meta['panels'][name];g=panel['independent_geometry_registration']
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,g)
                rep=next((x for x in repairs if x['reference']==name and x['component']==key),None)
                for j,(native,point) in enumerate(zip(p,xy)):
                    if rep is None:support=oldsupport[name,key][j]
                    else:
                        qi=len(p)-1-j if rep['reverse'] else j
                        fit_count=len(p)-len(rep['native_before'])+rep['fit']['unchanged_body_start']
                        support='own_source_shock_entry_refit' if qi<fit_count else 'parent_source_trace'
                        if qi<12:support='own_source_shock_junction_reconstruction'
                    w.writerow([name,key,e['level'],e['branch'],j,*native,*point,support])
    return meta,sets,common

def source_overlay(meta):
    raw=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    fig,axs=plt.subplots(2,3,figsize=(10.5,3.0),constrained_layout=True)
    for row,rep in enumerate(meta['local_425_repairs']):
        name=rep['reference'];q=np.array(rep['native_before']);p=np.array(rep['native_after'])
        y=1280-q[:,1] if name=='Kopriva' else q[:,1]
        x0=q[:,0].min()-5;x1=q[:,0].max()+4;y0=y.min()-6;y1=y.max()+6
        for col in range(3):
            ax=axs[row,col];ax.imshow(raw,cmap='gray',interpolation='nearest')
            if col:
                a=q if col==1 else p
                ax.plot(a[:,0],1280-a[:,1] if name=='Kopriva' else a[:,1],color='#ea9200' if col==1 else '#00a2dc',lw=.8)
            ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(name+': '+['original source','previous tracing','source refit'][col],fontsize=10)
    fig.savefig(FIG/'temperature_T425_source_entry_correction.png',dpi=230,bbox_inches='tight',pad_inches=.07);plt.close(fig)

def distance(points,paths):
    edges=[np.stack([a[:-1],a[1:]],axis=1) for a in paths if len(a)>1]
    if not edges:return np.array([])
    edges=np.concatenate(edges);aa=edges[:,0];v=edges[:,1]-aa;vv=np.sum(v*v,axis=1)
    keep=vv>1e-20;aa=aa[keep];v=v[keep];vv=vv[keep]
    ans=[]
    for first in range(0,len(points),80):
        delta=points[first:first+80,None,:]-aa[None,:,:]
        u=np.clip(np.sum(delta*v,axis=2)/vv,0,1)
        ans.extend(np.sqrt(np.min(np.sum((delta-u[:,:,None]*v)**2,axis=2),axis=1)))
    return np.array(ans)

def contour_sets(field,factor):
    a={k:subdivide(field[k],factor) if factor>1 else field[k] for k in ['X','Y','T']}
    fig,ax=plt.subplots();cs=ax.contour(a['X'],a['Y'],a['T'],levels=LEVELS);paths=cs.allsegs;plt.close(fig)
    return a,paths

def rendering_checks(field):
    arrays={};paths={}
    for factor in [1,8,16]:arrays[factor],paths[factor]=contour_sets(field,factor)
    checks=[]
    for name,roi in dict(wall=(.20,.68,-1.01,-.59),shock=(.35,1.,-2.64,-1.96)).items():
        for pair in [(1,16),(8,16)]:
            errors=[]
            for a,b in [pair,pair[::-1]]:
                for level,pp in zip(LEVELS,paths[a]):
                    ix=int(round((level-4.25)/.25));points=np.vstack([p for p in pp if len(p)])
                    good=(points[:,0]>roi[0])&(points[:,0]<roi[1])&(points[:,1]>roi[2])&(points[:,1]<roi[3])
                    points=points[good][::max(1,int(good.sum())//300)]
                    if len(points):errors.extend(distance(points,paths[b][ix]).tolist())
            checks.append(dict(region=name,subdivision_pair=pair,max_position_change_R=max(errors),
                rms_position_change_R=float(np.sqrt(np.mean(np.array(errors)**2)))))
    assert max(x['max_position_change_R'] for x in checks if x['subdivision_pair']==(8,16))<.00025
    return arrays[16],checks

def validate_reference_fluid_domain(refs):
    """Reject hidden reference geometry inside the isothermal cylinder."""
    for key,p in refs.items():
        radius=np.hypot(p[:,0]-1,p[:,1])
        if not np.all(np.isfinite(p)) or radius.min()<=1.:
            raise ValueError(f'Reference contour {key} enters the cylinder solid (min r/R={radius.min():.8f}); inspect its source trace before rendering.')

def plot(field,refs,tag='local_review'):
    validate_reference_fluid_domain(refs)
    colors=dict(Present=COLORS['secondary'],Kopriva=COLORS['primary'],Zhong='#14836d')
    patterns=dict(Kopriva=(0,(3.2,1.8)),Zhong=(1.5,(3.5,1.5,1.0,1.5)))
    plt.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'stix','pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(3.7,6.5));fig.subplots_adjust(left=.22,right=.97,bottom=.10,top=.89)
    c=ax.contour(field['X'],field['Y'],field['T'],levels=LEVELS,colors=colors['Present'],linewidths=.9)
    c.set_capstyle('round');c.set_joinstyle('round');lines=[]
    for name in ['Kopriva','Zhong']:
        for key,p in refs.items():
            if not key.startswith(name+'_'):continue
            if key.endswith('_shock_facing') and p[0,0]>p[-1,0]:p=p[::-1]
            lines+=ax.plot(p[:,0],p[:,1],color=colors[name],ls=patterns[name],lw=.8)
            for arm in [p,p[::-1]]:
                if abs(arm[0,0]-1)>1e-7:continue
                ar=np.r_[0,np.cumsum(np.linalg.norm(np.diff(arm,axis=0),axis=1))]
                last=max(2,int(np.searchsorted(ar,.0065)))
                lines+=ax.plot(arm[:last+1,0],arm[:last+1,1],color=colors[name],lw=.8,solid_capstyle='round')
    phi=np.linspace(0,np.pi/2,500);x=1-np.cos(phi);y=-np.sin(phi)
    ax.fill_between(x,y,0,color='#f2f2f2',zorder=3);ax.plot(x,y,color='#222222',lw=.9,zorder=4)
    ax.plot(field['X'][:,-1],field['Y'][:,-1],color='#888888',lw=.6,zorder=1)
    ax.set_xlim(-.54,1);ax.set_ylim(-2.70,0);ax.set_aspect('equal')
    ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
    ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([0,-.5,-1,-1.5,-2,-2.5])
    ax.legend([Line2D([],[],color=colors['Present']),Line2D([],[],color=colors['Kopriva'],ls=patterns['Kopriva']),
        Line2D([],[],color=colors['Zhong'],ls=patterns['Zhong'])],['Present','Kopriva (spectral)','Zhong (5th order)'],loc='lower center',bbox_to_anchor=(.5,1.02),frameon=False,borderaxespad=0)
    ax.text(.64,-.27,r'$T/T_\infty$',ha='center',fontsize=11,zorder=5)
    ax.text(.64,-.43,'4.25–7.50\n(step 0.25)',ha='center',va='center',fontsize=10,zorder=5)
    for label,pos in [('7.00',(-.15,-.60)),('6.50',(-.05,-.93)),('6.00',(.14,-1.25)),('5.50',(.32,-1.56)),('5.00',(.47,-1.88)),('4.50',(.73,-2.20))]:
        ax.text(*pos,label,ha='center',va='center',fontsize=10,zorder=5,bbox=dict(facecolor='white',edgecolor='none',pad=.1,alpha=.8))
    style=apply(fig,.44);c.set_linewidths(.9/style['print_scale'])
    for line in lines:line.set_linewidth(.8/style['print_scale']);line.set_dash_capstyle('round');line.set_dash_joinstyle('round')
    for ext in ['png','pdf','svg']:fig.savefig(FIG/f'cylinder_temperature_threeway_{tag}.{ext}',dpi=360,bbox_inches='tight',pad_inches=.10)
    for txt in list(ax.texts):txt.remove()
    for region,roi,ticks in [
        ('wall',(.20,.68,-1.01,-.59),([.2,.4,.6],[-.6,-.8,-1.])),
        ('shock',(.35,1.,-2.64,-1.96),([.4,.7,1],[-2,-2.3,-2.6])),
        ('outlet',(.50,1.,-1.40,-.93),([.5,.75,1.],[-1,-1.2,-1.4]))]:
        ax.set_xlim(roi[0],roi[1]);ax.set_ylim(roi[2],roi[3]);ax.set_xticks(ticks[0]);ax.set_yticks(ticks[1])
        ax.set_position([.23,.18,.72,.68]);fig.set_size_inches(4.4,5.1 if region=='shock' else 4.4)
        for ext in ['png','pdf','svg']:fig.savefig(FIG/f'cylinder_temperature_{region}_{tag}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.10)
    plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    frozen=json.loads((R/'results/temperature_registration_diagnosis/checks.json').read_text(encoding='utf8'))['frozen_sha256']
    for p,v in frozen.items():assert sha(R/p)==v
    meta,sets,refs=reference_stage()
    source_overlay(meta)
    raw=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    fine,checks=rendering_checks(raw)
    print('Cell subdivision checks',checks,flush=True)
    plot(fine,refs)
    for p,v in frozen.items():assert sha(R/p)==v
    result=dict(status='AWAITING_VISUAL_QA',reference_source_refits=len(meta['local_425_repairs']),unchanged_reference_components=30,
        source_and_paper_sha256=frozen,subdivision_factor=16,original_nodes_bit_identical=True,
        rendering_model='Same tensor bilinear interpolant, denser sampling inside original cells; no cubic smoothing, new CFD, filtering or temperature rescaling.',
        contour_rendering_checks=checks,nearwall_reference_positions_unchanged=True,
        grey_line_is_computed_shock_not_reference_shocks=True,paper_replaced=False,production_runs_launched=False)
    (OUT/'checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print('Two-region preview exported.',flush=True)

if __name__=='__main__':main()
