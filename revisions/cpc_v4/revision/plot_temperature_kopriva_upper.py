"""Full common spatial window and identical14 contour levels for both datasets."""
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
from pointwise_plot_style import apply,COLORS

data=R/'results/temperature_kopriva_upper'
out=R/'results/temperature_kopriva_upper'
reg=json.loads((out/'registration.json').read_text(encoding='utf-8'))['registration']
segments=np.load(data/'reference_vector_segments.npz')
field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
levels=np.arange(4.25,7.501,.25)
limits=dict(x=[-.54,1.0],y=[-2.70,0.0])
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom',
 'mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic',
 'pdf.fonttype':42,'svg.fonttype':'none'})

def physical(p):
 return np.c_[1+(p[:,0]-reg['outlet_shear']*p[:,1]-reg['outlet_intercept'])/reg['x_pixels_per_radius'],
              (reg['flow_axis_pixel_y']+reg['flow_axis_slope']*(p[:,0]-reg['flow_axis_pixel_x_reference'])-p[:,1])/reg['y_pixels_per_radius']]

fig,ax=plt.subplots(figsize=(3.7,6.5));fig.subplots_adjust(left=.22,right=.97,bottom=.10,top=.91)
contours=ax.contour(field['X'],field['Y'],field['T'],levels=levels,colors=COLORS['secondary'],linewidths=.8)
for key in segments.files:
 p=physical(segments[key]);ax.plot(p[:,0],p[:,1],color=COLORS['primary'],ls=(0,(4,2.4)),lw=.85)
ang=np.linspace(0,np.pi/2,400);x=1-np.cos(ang);y=-np.sin(ang)
ax.fill_between(x,y,0,color='#f2f2f2',zorder=3);ax.plot(x,y,color='#222222',lw=.9,zorder=4)
ax.plot(field['X'][:,-1],field['Y'][:,-1],color='#888888',lw=.6,zorder=1)
ax.set_xlim(*limits['x']);ax.set_ylim(*limits['y']);ax.set_aspect('equal')
ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([0,-.5,-1,-1.5,-2,-2.5])
ax.legend([Line2D([],[],color=COLORS['secondary']),Line2D([],[],color=COLORS['primary'],ls='--')],
 ['Present','Kopriva (spectral)'],loc='lower center',bbox_to_anchor=(.5,1.02),ncol=1,frameon=False,borderaxespad=0)
ax.text(.64,-.27,r'$T/T_\infty$',ha='center',fontsize=11,zorder=5)
ax.text(.64,-.43,'4.25–7.50\n(step 0.25)',ha='center',va='center',fontsize=10,zorder=5)
for label,pos in [('7.00',(-.15,-.60)),('6.50',(-.05,-.93)),
                  ('6.00',(.14,-1.25)),('5.50',(.32,-1.56)),('5.00',(.47,-1.88)),
                  ('4.50',(.73,-2.20))]:
 ax.text(*pos,label,ha='center',va='center',fontsize=10,zorder=5,
         bbox={'facecolor':'white','edgecolor':'none','pad':.1,'alpha':.8})
style=apply(fig,.44)
if hasattr(contours,'set_linewidths'):contours.set_linewidths(.9/style['print_scale'])
else:
 for collection in contours.collections:collection.set_linewidth(.9/style['print_scale'])
for ext in ['pdf','png','svg']:
 fig.savefig(R/'figures_new/short_completion'/('cylinder_temperature_kopriva_upper_preview.'+ext),dpi=360,bbox_inches='tight',pad_inches=.055)
for artist in list(ax.texts): artist.remove()
ax.set_xlim(.50,1.0); ax.set_ylim(-1.40,-.93); ax.set_xticks([.5,.75,1]); ax.set_yticks([-1,-1.2,-1.4]); ax.set_aspect('equal'); ax.set_position([.22,.18,.72,.72]); fig.set_size_inches(4.0,4.2)
for ext in ['png','pdf','svg']: fig.savefig(R/'figures_new/short_completion'/('cylinder_temperature_kopriva_upper_zoom.'+ext),dpi=300,bbox_inches='tight',pad_inches=.055)
plt.close(fig)
record=dict(status='AWAITING_VISUAL_QA',registration=reg,
 source_extraction='extraction_manifest.json',
 source_field_sha256=hashlib.sha256((R/'results/available_restart_audit/circular_cylinder_midspan.npz').read_bytes()).hexdigest(),
 common_display_limits=limits,reference_and_present_levels=levels.tolist(),
 source_components=len(segments.files),
 interpretation='Fourteen-level spectral reference from the upper half of Zhong Figure16, attributed there to Kopriva. Native-source interpolation under numerals and brief scan gaps; source-only tangent continuation at the fixed outlet. No present-field prior.',
 identical_spatial_window_and_aspect_for_both=True,computed_values_modified=False,style=style,
 production_runs_launched=False,paper_replaced=False)
(out/'preview_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print('Full shared window',limits,'levels',len(levels),'source segments',len(segments.files))
