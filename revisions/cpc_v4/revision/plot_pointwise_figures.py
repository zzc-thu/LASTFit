from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,MultipleLocator
sys.path.insert(0,str(R/'revision'))
import pointwise_plot_style as shared_style
O=R/'figures_new/pointwise';O.mkdir(exist_ok=True)
assert (R/'revision/pointwise_figure_contract.json').exists()
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom',
 'mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold',
 'mathtext.bfit':'Times New Roman:bold:italic',
 'font.size':10,'axes.labelsize':12,'xtick.labelsize':9.5,'ytick.labelsize':9.5,
 'legend.fontsize':8.5,'axes.linewidth':.75,'lines.linewidth':1.25,
 'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
C={'wall':'#185ac8','shock':'#ce3b30'}
assets=[]
def save(fig,name,source,notes):
    printed=shared_style.apply(fig,.47 if name.startswith('cone_') or name in ['parabola_p','parabola_w','parabola_dp','parabola_d2p'] else 1.)
    for ext in ['pdf','svg','png','tiff']:
        path=O/(name+'.'+ext)
        kwargs=dict(dpi=600 if ext=='tiff' else 300)
        if ext=='tiff':kwargs['pil_kwargs']={'compression':'tiff_lzw'}
        fig.savefig(path,**kwargs)
    assets.append(dict(stem='figures_new/pointwise/'+name,source=source,notes=notes,printed_style=printed,
                       png_sha256=hashlib.sha256((O/(name+'.png')).read_bytes()).hexdigest()))
    plt.close(fig)
def style(ax):
    ax.grid(True,color='.9',lw=.45);ax.set_axisbelow(True)
    ax.tick_params(direction='in',top=True,right=True,length=3)
data=np.load(R/'results/pointwise_short/plot_curves.npz')
def para_panel(ax,kind):
    for surface,label in [('wall','Wall'),('shock','Post-shock')]:
        if kind in ['p','w']:
            a=data[kind+'_'+surface+'_present'];b=data[kind+'_'+surface+'_reference']
            a=a[(a[:,0]>=-1)&(a[:,0]<=1.5)];b=b[(b[:,0]>=-1)&(b[:,0]<=1.5)]
            ax.plot(a[:,0],a[:,1],c=C[surface],ls='-' if surface=='wall' else '--',label='Present, '+label.lower())
            ax.plot(b[:,0],b[:,1],ls='none',marker='o' if surface=='wall' else 's',ms=3.7,
                    mfc='white',mec=C[surface],mew=.8,label='Zhong, '+label.lower())
        else:
            a=data['dp_'+surface];a=a[(a[:,0]>=-1)&(a[:,0]<=1.5)]
            ax.plot(a[:,0],a[:,1 if kind=='dp' else 2],c=C[surface],ls='-' if surface=='wall' else '--',label=label)
    ax.set_xlim(-1,1.5);ax.set_xticks([-1,-.5,0,.5,1,1.5]);ax.set_xlabel('$x$')
    labels={'p':r'$\bar p=p/p_\infty$','w':r'$\omega_z$',
            'dp':r'$\mathrm{d}\bar p/\mathrm{d}x$','d2p':r'$\mathrm{d}^2\bar p/\mathrm{d}x^2$'}
    ax.set_ylabel(labels[kind]);style(ax)
    ax.legend(loc='best',frameon=True,framealpha=.96,edgecolor='.8',fontsize=7.9)
    if kind in ['dp','d2p']:ax.ticklabel_format(axis='y',style='sci',scilimits=(-3,3),useMathText=True)
for kind in ['p','w','dp','d2p']:
    fig,ax=plt.subplots(figsize=(3.65,2.85));para_panel(ax,kind)
    fig.subplots_adjust(left=.205,bottom=.205,right=.97,top=.94)
    save(fig,'parabola_'+kind,'inputs/pointwise_sources/parabola',
         'Full tabulated comparison domain; blue wall/red post-shock in every panel. Derivatives use explicit 7-point degree-5 local fits.' if kind in ['dp','d2p'] else 'Original sampled present/reference curves; all comparison intervals visible.')
fig,axs=plt.subplots(2,2,figsize=(7.3,5.7))
for ax,kind,letter in zip(axs.flat,['p','w','dp','d2p'],'abcd'):
    para_panel(ax,kind);ax.text(.5,-.34,'('+letter+')',ha='center',transform=ax.transAxes)
fig.subplots_adjust(left=.105,bottom=.16,right=.98,top=.97,wspace=.35,hspace=.65)
save(fig,'parabola_composite','results/pointwise_short/plot_curves.npz','Preview of four panels; manuscript uses individual vector panels.')
# Original numerical profiles, with explicit round temperature ticks and no point filtering.
p=np.load(R/'inputs/pointwise_sources/hifire_profiles/profiles.npz')
meta=json.loads((R/'inputs/pointwise_sources/hifire_profiles/profiles_metadata.json').read_text(encoding='utf-8'))
fig,axs=plt.subplots(2,3,figsize=(7.35,4.85))
temperature_settings=[(5.5,8.,.5),(3.5,6.,.5),(2.,6.,1.)]
for c,station in enumerate([40,81,121]):
    maxh=max(float(p[f'{axis}_{station}_d'].max()) for axis in ['long','short'])*1000
    for row,var in enumerate(['u','t']):
        ax=axs[row,c]
        for axis,color,ls,label in [('long',C['wall'],'-','Long axis'),('short',C['shock'],'--','Short axis')]:
            key=f'{axis}_{station}';ax.plot(p[key+'_'+var],p[key+'_d']*1000,c=color,ls=ls,label=label)
        xwall=next(v['x_wall_mm'] for v in meta['profiles'] if v['station_index']==station)
        ax.set_title('$x='+f'{xwall:.3f}'+r'$ mm',fontsize=11.5,pad=6)
        ax.set_ylim(0,maxh*1.035);ax.yaxis.set_major_locator(MaxNLocator(4,steps=[1,2,2.5,5,10]))
        if c==0:ax.set_ylabel(r'$h$ ($10^{-3}$)')
        ax.set_xlabel(r'$|\boldsymbol{u}|$' if row==0 else '$T$')
        if row==0:
            ax.set_xlim(0,1.02*max(float(p[f'{axis}_{station}_u'].max()) for axis in ['long','short']))
            ax.xaxis.set_major_locator(MaxNLocator(4))
        else:
            lo,hi,step=temperature_settings[c];ax.set_xlim(lo,hi);ax.xaxis.set_major_locator(MultipleLocator(step))
        style(ax);ax.text(.5,-.43,'('+chr(ord('a')+row*3+c)+')',ha='center',transform=ax.transAxes,fontsize=10)
handles,labels=axs[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper center',ncol=2,bbox_to_anchor=(.52,1.005),frameon=False,fontsize=10)
fig.subplots_adjust(left=.105,right=.985,bottom=.13,top=.87,wspace=.35,hspace=.9)
save(fig,'hifire_normal_profiles','inputs/pointwise_sources/hifire_profiles/profiles.npz',
     'Exact original profile points retained. T limits/ticks rounded; h plotted in 1e-3 nondimensional units. Same physical stations as original.')
# Make the small cone discrepancies visible without stretching the pressure axes.
for meridian in ['leeward','windward']:
    a=data['cone_'+meridian+'_present'];b=data['cone_'+meridian+'_reference'];a=a[np.argsort(a[:,0])]
    keep=(b[:,0]>=a[:,0].min())&(b[:,0]<=a[:,0].max());b=b[keep];order=np.argsort(b[:,0]);b=b[order]
    err=np.interp(b[:,0],a[:,0],a[:,1])-b[:,1]
    fig,(ax,dx)=plt.subplots(2,1,figsize=(3.6,3.55),sharex=True,gridspec_kw={'height_ratios':[2.4,1]})
    ax.plot(a[:,0],a[:,1],c=C['shock'],label='Present')
    ax.plot(b[:,0],b[:,1],ls='none',marker='o',ms=3.2,mfc='white',mec=C['wall'],mew=.8,label='Li et al.')
    ax.set_ylabel(r'$p_w/p_\infty$');ax.legend(frameon=False);style(ax)
    dx.axhline(0,c='.45',lw=.7);dx.plot(b[:,0],err,c=shared_style.COLORS['residual'],marker='.',ms=3)
    dx.set_ylabel(r'$\Delta(p_w/p_\infty)$',fontsize=10);dx.set_xlabel(r'$s/r_n$');style(dx)
    dx.set_xlim(0,3.3);dx.yaxis.set_major_locator(MaxNLocator(3));dx.xaxis.set_major_locator(MaxNLocator(5))
    fig.subplots_adjust(left=.21,right=.98,bottom=.15,top=.97,hspace=.09)
    save(fig,'cone_'+meridian,'inputs/pointwise_sources/cone',
         'Upper axes retain original pressure data. Lower axes show present-minus-reference at reference stations by linear interpolation; no CFD rerun.')
previous=R/'revision/pointwise_figure_assets.json'
if previous.exists():
    old=json.loads(previous.read_text(encoding='utf-8'))
    names={a['stem'] for a in assets};assets += [a for a in old['assets'] if a['stem'] not in names and not a['stem'].endswith('/cylinder_cp')]
(R/'revision/pointwise_figure_assets.json').write_text(json.dumps(dict(backend='Python',assets=assets,original_Figure_files_modified=False,
 frequency_or_time_histories_modified=False),ensure_ascii=False,indent=2),encoding='utf-8')
print('Exported '+str(len(assets))+' source-based figure sets in PDF/SVG/PNG/TIFF.')
