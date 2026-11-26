from pathlib import Path
import sys,json
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages');sys.path.insert(0,str(R/'revision'))
import numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Affine2D
from matplotlib.lines import Line2D
from PIL import Image
from pointwise_plot_style import apply,COLORS
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','svg.fonttype':'none','pdf.fonttype':42})
d=np.load(R/'results/primary_reference_comparisons/plot_data.npz');meta=json.loads((R/'results/primary_reference_comparisons/analysis.json').read_text(encoding='utf-8'))
out=R/'figures_new/short_completion'
def save(fig,name,fraction):
    apply(fig,fraction)
    for ext in ['pdf','svg','png']:fig.savefig(out/(name+'.'+ext),dpi=360,bbox_inches='tight',pad_inches=.07)
    plt.close(fig)
for name in ['leeward','windward']:
    fig,(ax,dx)=plt.subplots(2,1,figsize=(3.6,3.55),sharex=True,gridspec_kw={'height_ratios':[2.4,1]})
    s=d['cone_s'];pre=d[name+'_present'];ref=d[name+'_reference']
    ax.plot(s,pre,color=COLORS['secondary'],label='Present');ax.plot(s,ref,color=COLORS['primary'],ls='--',label='Li et al. (solid curve)');ax.legend(frameon=False)
    ax.set_ylabel(r'$p_w/p_\infty$');dx.plot(s,pre-ref,color=COLORS['residual']);dx.axhline(0,color='.5',lw=.65)
    dx.set_xlabel(r'$s/r_n$');dx.set_ylabel(r'$\Delta(p_w/p_\infty)$');dx.set_xlim(0,3.3)
    for a in [ax,dx]:a.grid(True)
    fig.subplots_adjust(left=.21,right=.98,bottom=.15,top=.97,hspace=.09)
    save(fig,'cone_primary_'+name,.47)
fig,ax=plt.subplots(figsize=(5.2,2.8));fig.subplots_adjust(left=.16,right=.98,bottom=.24,top=.94)
ax.plot(d['cone_native_s'],d['cone_native_present_difference'],color=COLORS['secondary'],label='Present')
ax.plot(d['cone_reference_dense_s'],d['cone_reference_dense_difference'],color=COLORS['primary'],ls='--',label='Li et al. (digitized)')
ax.set_xlabel(r'$s/r_n$');ax.set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$');ax.grid(True);ax.legend(frameon=False);ax.set_xlim(.0,3.05)
save(fig,'cone_primary_asymmetry',.65)
fig,ax=plt.subplots(figsize=(3.7,2.95));fig.subplots_adjust(left=.20,right=.97,bottom=.21,top=.94)
ax.plot(d['heat_theta'],d['heat_archive_normalized'],color=COLORS['secondary'],label='Present')
ax.plot(d['heat_reference_theta'],d['heat_reference_normalized'],color=COLORS['primary'],ls='--',label='Kopriva, spectral')
ax.plot(d['heat_experiment_theta'],d['heat_experiment_normalized'],color='black',ls='none',marker='o',mfc='white',ms=3.5,label='Tewfik & Giedt')
ax.set_xlabel(r'$\theta\ (\mathrm{deg})$');ax.set_ylabel(r'$Q/Q_s$');ax.set_xlim(0,90);ax.set_ylim(0,1.08);ax.legend(frameon=False);ax.grid(True)
save(fig,'cylinder_reference_heatflux',.47)
print('Pressure and heat-transfer comparisons plotted. Temperature is rebuilt separately from source-resolved vector lines.')
