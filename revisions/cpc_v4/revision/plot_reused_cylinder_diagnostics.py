"""Quantitative figures from the immutable released restart; no new flow solve."""
from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pointwise_plot_style import apply,COLORS
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom',
 'mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold',
 'pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True})
D=R/'results/available_restart_audit';a=np.load(D/'circular_cylinder_midspan.npz')
assert all(np.all(np.isfinite(a[n])) for n in ['X','Y','Z','T'])
i=int(np.argmin(a['X'][:,0]));wall=np.array([a[n][i,0] for n in ['X','Y','Z']])
h=np.sqrt(sum((a[n][i,:]-wall[k])**2 for k,n in enumerate(['X','Y','Z'])))
t=a['T'][i,:];assert h[0]==0 and np.all(np.diff(h)>0)
assert abs(h[-1]-a['H'][i])<1e-12
out=R/'figures_new/short_completion';out.mkdir(exist_ok=True)
contract=dict(backend='Python',claim='The released cylinder restart supplies a temperature profile and its physical-coordinate derivative diagnostics without a new production solve.',
 evidence='Owned midspan cells from eight locked dd59 native restart pairs; no exterior ghost values plotted.',
 exports=['PDF','SVG','PNG'],risks=['Separate archived field, not certified the same snapshot as the retained pressure curve','Rounded released temperatures differ slightly from published reference conditions','No repaired-solver steady convergence claim'])
(R/'revision/cylinder_reuse_figure_contract.json').write_text(json.dumps(contract,indent=2),encoding='utf-8')
assets=[]
def save(fig,name,fraction):
    style=apply(fig,fraction)
    for ext in ['pdf','svg','png']:fig.savefig(out/(name+'.'+ext),dpi=360,bbox_inches='tight',pad_inches=.07)
    assets.append(dict(name=name,printed_style=style,png_sha256=hashlib.sha256((out/(name+'.png')).read_bytes()).hexdigest()))
    plt.close(fig)
fig,ax=plt.subplots(figsize=(3.6,2.85));fig.subplots_adjust(left=.18,right=.80,bottom=.23,top=.95)
levels=np.arange(3.75,7.751,.25)
cf=ax.contourf(a['X'],a['Y'],a['T'],levels=levels,cmap='viridis')
ax.plot(a['X'][:,0],a['Y'][:,0],color='black');ax.plot(a['X'][:,-1],a['Y'][:,-1],color='black',ls='--')
ax.set_aspect('equal');ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
ax.set_xlim(-.52,.85);ax.set_ylim(0,1.25)
cb=fig.colorbar(cf,ax=ax,shrink=.86,pad=.04,ticks=[4,5,6,7,7.5]);cb.set_label(r'$T/T_\infty$')
save(fig,'cylinder_temperature_archive',.47)
def derivatives(x,y,width=7):
    result=np.empty((len(x),2))
    for j in range(len(x)):
        lo=min(max(j-width//2,0),len(x)-width);ix=slice(lo,lo+width)
        scale=np.max(np.abs(x[ix]-x[j]));z=(x[ix]-x[j])/scale
        c=np.polynomial.polynomial.polyfit(z,y[ix],5)
        result[j]=c[1]/scale,2*c[2]/scale**2
    assert np.all(np.isfinite(result));return result
der=derivatives(h,t);der9=derivatives(h,t,9)
# Independent analytic-coordinate check on the same nonuniform locations.
check=derivatives(h,h**3);analytic=np.column_stack([3*h**2,6*h])
assert np.max(np.abs(check-analytic))<1e-9
fig,axes=plt.subplots(1,3,figsize=(11.4,3.25),sharex=True)
fig.subplots_adjust(left=.065,right=.99,bottom=.24,top=.94,wspace=.48)
yvalues=[t,der[:,0],der[:,1]]
ylabels=[r'$T/T_\infty$',r'$\mathrm{d}(T/T_\infty)/\mathrm{d}(h/R)$',r'$\mathrm{d}^2(T/T_\infty)/\mathrm{d}(h/R)^2$']
for ax,y,label in zip(axes,yvalues,ylabels):
    ax.plot(h,y,color=COLORS['primary'])
    ax.set_xlabel(r'$h/R$');ax.set_ylabel(label);ax.grid(True);ax.set_xlim(0,.51)
axes[0].set_ylim(5.0,7.9)
axes[0].set_yticks([5.5,6.0,6.5,7.0,7.5])
axes[0].text(.04,.91,r'$\Delta/R=0.48547$',transform=axes[0].transAxes)
save(fig,'cylinder_temperature_derivatives',.98)
with (D/'cylinder_stagnation_profile.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['h_over_R','T_over_Tinfty']);w.writerows(zip(h,t))
with (D/'cylinder_temperature_derivatives.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['h_over_R','T_over_Tinfty','dT_ratio_dh_ratio','d2T_ratio_dh_ratio2']);w.writerows(zip(h,t,der[:,0],der[:,1]))
meta=dict(source='Locked dd59 example/circular_cylinder/restart',grid=[101,61,20],partition=[4,2],midspan_plane_one_based=10,
 wall_T_ratio=float(t[0]),source_Tinf_K=39.67,source_Twall_K=39.67*float(t[0]),
 stagnation_standoff_over_R=float(h[-1]),stagnation_max_T_ratio=float(t.max()),shock_T_ratio=float(t[-1]),
 source_npz_sha256=hashlib.sha256((D/'circular_cylinder_midspan.npz').read_bytes()).hexdigest(),
 original_pressure_figure_or_0147_table_changed=False,production_flow_recomputed=False,assets=assets,
 derivative_postprocessing=dict(coordinate='h/R',temperature='T/Tinfty',polynomial_degree=5,neighbors=7,
  endpoint_rule='shifted one-sided seven-point sets',sampling='all original 61 wall-normal points; no additional filtering or removed samples',
  scope='Postprocessing smoothness diagnostics, not external temperature-curve validation or an independent PDE convergence test.',
  analytic_cubic_max_abs_error=float(np.max(np.abs(check-analytic))),
  seven_vs_nine_point_relative_max_sensitivity=[float(np.max(np.abs(der[:,k]-der9[:,k]))/max(np.max(np.abs(der[:,k])),1e-30)) for k in [0,1]]))
(D/'cylinder_temperature_diagnostics.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
