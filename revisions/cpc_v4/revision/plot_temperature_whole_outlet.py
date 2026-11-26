"""Readable source traces and explicitly marked obscured reconstructions."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from pointwise_plot_style import apply,COLORS
from review_temperature_whole_nearwall import native
from smooth_reference_outlet_curves import SPECS

OUT=R/'results/temperature_whole_outlet'
FIG=R/'figures_new/short_completion'
meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
assert meta['status']=='PASS_DIGITISATION_CROSSCHECK'
reference=np.load(OUT/'reference_curves_common_coordinates.npz')
fieldfile=R/'results/available_restart_audit/circular_cylinder_midspan.npz'
assert hashlib.sha256(fieldfile.read_bytes()).hexdigest()=='06aae50e0e2667447deb765407c6b6ffc3ece4f4fa8f6bf912accf6303bbbca5'
field=np.load(fieldfile)
levels=np.arange(4.25,7.501,.25)
colors=dict(Present=COLORS['secondary'],Kopriva=COLORS['primary'],Zhong='#14836d')
patterns=dict(Kopriva=(0,(3.2,1.8)),Zhong=(1.5,(3.5,1.5,1.0,1.5)))
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom',
    'mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic',
    'pdf.fonttype':42,'svg.fonttype':'none'})

fig,ax=plt.subplots(figsize=(3.7,6.5));fig.subplots_adjust(left=.22,right=.97,bottom=.10,top=.89)
contours=ax.contour(field['X'],field['Y'],field['T'],levels=levels,colors=colors['Present'],linewidths=.9)
contours.set_capstyle('round');contours.set_joinstyle('round')
ref_lines=[]
reconstruction_limits={}
for repair in meta['whole_nearwall_repairs']:
    if repair['kind']!='paired_source_position_transition':continue
    for name,fieldname in [('Kopriva','upper_visible_angle_start'),('Zhong','lower_visible_angle_start')]:
        reconstruction_limits[f"{name}_T{repair['level']:.2f}_shock_facing"]=repair['fit'][fieldname]
whole_turn_tags={f"{r['reference']}_T{r['level']:.2f}_{r['branch']}" for r in meta['whole_outlet_repairs']}
for name in ['Kopriva','Zhong']:
    for key in reference.files:
        if key.startswith(name+'_'):
            p=reference[key]
            if key.endswith('_shock_facing') and p[0,0]>p[-1,0]:p=p[::-1]
            obscured=np.zeros(len(p),bool)
            if key in reconstruction_limits:
                angle=np.degrees(np.arctan2(-p[:,1],1-p[:,0]));obscured|=angle<reconstruction_limits[key]
            if key in whole_turn_tags:
                g=meta['panels'][name]['independent_geometry_registration'];pix=native(p,g)
                obscured|=pix[:,0]>g['outlet_shear']*pix[:,1]+g['outlet_intercept']-3
                for x0,y0,x1,y1 in SPECS[name]['boxes']:
                    obscured|=(pix[:,0]>=x0-2)&(pix[:,0]<=x1+2)&(pix[:,1]>=y0-2)&(pix[:,1]<=y1+2)
            edges=np.r_[0,np.flatnonzero(obscured[1:]!=obscured[:-1])+1,len(p)]
            for start,end in zip(edges[:-1],edges[1:]):
                part=p[max(0,start-1):end]
                ref_lines+=ax.plot(part[:,0],part[:,1],color=colors[name],ls=patterns[name],lw=.8,alpha=.5 if obscured[start] else 1.)
            # A short, source-coordinate end cap prevents the final dash gap
            # from suggesting that the curve stops before the physical frame.
            if key in whole_turn_tags:
                for reverse in [False,True]:
                    arm=p[::-1] if reverse else p
                    if abs(arm[0,0]-1)>1e-7:continue
                    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(arm,axis=0),axis=1))]
                    end=max(2,int(np.searchsorted(arc,.0065)))
                    ref_lines+=ax.plot(arm[:end+1,0],arm[:end+1,1],color=colors[name],lw=.8,alpha=.5,solid_capstyle='round')
phi=np.linspace(0,np.pi/2,400);x=1-np.cos(phi);y=-np.sin(phi)
ax.fill_between(x,y,0,color='#f2f2f2',zorder=3);ax.plot(x,y,color='#222222',lw=.9,zorder=4)
ax.plot(field['X'][:,-1],field['Y'][:,-1],color='#888888',lw=.6,zorder=1)
ax.set_xlim(-.54,1);ax.set_ylim(-2.70,0);ax.set_aspect('equal')
ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([0,-.5,-1,-1.5,-2,-2.5])
ax.legend([Line2D([],[],color=colors['Present']),
           Line2D([],[],color=colors['Kopriva'],ls=patterns['Kopriva']),
           Line2D([],[],color=colors['Zhong'],ls=patterns['Zhong']),
           Line2D([],[],color='#777777',alpha=.5,ls='--')],
    ['Present','Kopriva (spectral)','Zhong (5th order)','Pale: reconstructed'],loc='lower center',
    bbox_to_anchor=(.5,1.02),frameon=False,borderaxespad=0)
ax.text(.64,-.27,r'$T/T_\infty$',ha='center',fontsize=11,zorder=5)
ax.text(.64,-.43,'4.25–7.50\n(step 0.25)',ha='center',va='center',fontsize=10,zorder=5)
for label,pos in [('7.00',(-.15,-.60)),('6.50',(-.05,-.93)),('6.00',(.14,-1.25)),
                  ('5.50',(.32,-1.56)),('5.00',(.47,-1.88)),('4.50',(.73,-2.20))]:
    ax.text(*pos,label,ha='center',va='center',fontsize=10,zorder=5,
        bbox=dict(facecolor='white',edgecolor='none',pad=.1,alpha=.8))
style=apply(fig,.44)
contours.set_linewidths(.9/style['print_scale'])
for line in ref_lines:
    line.set_linewidth(.8/style['print_scale'])
    line.set_dash_capstyle('round');line.set_dash_joinstyle('round')
for ext in ['png','pdf','svg']:
    fig.savefig(FIG/('cylinder_temperature_threeway_whole_outlet_preview.'+ext),dpi=360,bbox_inches='tight',pad_inches=.055)
for text in list(ax.texts):text.remove()
ax.set_xlim(.50,1.0);ax.set_ylim(-1.40,-.93)
ax.set_xticks([.5,.75,1]);ax.set_yticks([-1,-1.2,-1.4]);ax.set_position([.22,.18,.72,.68]);fig.set_size_inches(4,4.4)
for ext in ['png','pdf','svg']:
    fig.savefig(FIG/('cylinder_temperature_threeway_whole_outlet_outlet.'+ext),dpi=300,bbox_inches='tight',pad_inches=.055)
for stem,limits,ticks in [
    ('wall',((.05,.65),(-1.00,-.53)),([.1,.3,.5],[-.6,-.8,-1.])),
    ('shock',((-.37,.38),(-2.08,-1.10)),([-.3,0,.3],[-1.2,-1.5,-1.8,-2.1]))]:
    ax.set_xlim(*limits[0]);ax.set_ylim(*limits[1]);ax.set_xticks(ticks[0]);ax.set_yticks(ticks[1])
    fig.set_size_inches(4.5,5.7 if stem=='shock' else 4.4)
    for ext in ['png','pdf','svg']:
        fig.savefig(FIG/f'cylinder_temperature_{stem}_whole_nearwall.{ext}',dpi=300,bbox_inches='tight',pad_inches=.055)
plt.close(fig)

# A separate QA plate overlays each reconstruction on its own original panel.
fig,axs=plt.subplots(1,2,figsize=(7.0,7.0),constrained_layout=True)
for ax,name in zip(axs,['Kopriva','Zhong']):
    folder='temperature_kopriva_upper' if name=='Kopriva' else 'temperature_outlet_recovery'
    native=np.load(R/meta['panels'][name]['native_source_file'])
    imagefile=R/'results/temperature_kopriva_upper/upper_source_reflected.png' if name=='Kopriva' else R/'inputs/reference_comparison/zhong1998_figure16.png'
    ax.imshow(Image.open(imagefile),cmap='gray',interpolation='nearest')
    for key in native:
        p=native[key];ax.plot(p[:,0],p[:,1],color='#e64135',lw=.65)
    ax.set_xlim(-3,368 if name=='Kopriva' else 350);ax.set_ylim(1282 if name=='Kopriva' else 1265,635)
    ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
    ax.set_title(name+(' (upper, reflected)' if name=='Kopriva' else ' (lower)'),fontsize=11)
fig.savefig(FIG/'cylinder_temperature_whole_outlet_reference_crosscheck.png',dpi=230);plt.close(fig)
record=dict(status='AWAITING_FINAL_VISUAL_QA',reference_methods=['Kopriva spectral','Zhong fifth-order'],
    common_levels=levels.tolist(),common_limits=dict(x=[-.54,1.0],y=[-2.70,0.0]),equal_axes=True,
    reference_sources_separate=True,source_data='reference_curves_common_coordinates.csv',
    source_comparison_is_digitisation_crosscheck=True,source_curves_are_not_averaged=True,shock_reference_strokes_drawn_from_source_boundary=True,
    computed_field_sha256=hashlib.sha256(fieldfile.read_bytes()).hexdigest(),
    CFD_values_modified=False,per_curve_alignment=False,production_runs_launched=False,paper_replaced=False,
    style=style)
(OUT/'preview_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print('Three-way full comparison, outlet zoom and source-panel QA plate exported.')
