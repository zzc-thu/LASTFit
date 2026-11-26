from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
assert (R/'revision/pointwise_figure_contract.json').exists()
O=R/'figures_new/pointwise'
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman',
 'mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','pdf.fonttype':42,'svg.fonttype':'none',
 'axes.linewidth':.75,'axes.labelsize':12,'font.size':10,'xtick.labelsize':9.5,'ytick.labelsize':9.5})
assets=[]
def save(fig,name,source,notes):
    for ext in ['pdf','svg','png','tiff']:
        kw=dict(dpi=600 if ext=='tiff' else 300)
        if ext=='tiff':kw['pil_kwargs']={'compression':'tiff_lzw'}
        fig.savefig(O/(name+'.'+ext),facecolor='white',bbox_inches='tight',pad_inches=.07,**kw)
    assets.append(dict(stem='figures_new/pointwise/'+name,source=source,notes=notes,
         png_sha256=hashlib.sha256((O/(name+'.png')).read_bytes()).hexdigest()));plt.close(fig)
data=np.load(R/'inputs/pointwise_sources/cone/surface_geometry_pressure.npz');w=data['wall'];outer=data['outer']
# Check the actual representation rather than inferring counts from directory names.
closure=float(np.max(abs(w[:,0]-w[:,-1])))
pole=float(np.max(abs(w[0,:20,:3]-w[1,20:40,:3])))
assert closure<1e-10 and pole<1e-10,(closure,pole)
physical=w[1:,:];outer=outer[1:,:];xyz=physical[:,:,:3];pbar=50.4*physical[:,:,3]
checks=dict(periodic_duplicate_max_error=closure,polar_ghost_half_turn_coordinate_error=pole,
 saved_shape=[201,151,41],physical_shape=[200,151,40],source='Archived field; no solver rerun',
 pressure_range=[float(pbar.min()),float(pbar.max())])
(R/'results/pointwise_short/cone_representation_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
def axes():
    fig=plt.figure(figsize=(4.3,3.65));ax=fig.add_axes([0,.10,.87,.88],projection='3d',computed_zorder=False)
    ax.view_init(elev=19,azim=-126);ax.set_box_aspect((np.ptp(xyz[:,:,0]),np.ptp(xyz[:,:,1]),np.ptp(xyz[:,:,2])))
    for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
        axis.pane.fill=False;axis.line.set_linewidth(.6)
    ax.grid(False);ax.set_xlabel(r'$x/r_n$',fontsize=15,labelpad=4);ax.set_ylabel(r'$y/r_n$',fontsize=15,labelpad=4)
    ax.set_zlabel(r'$z/r_n$',fontsize=15,labelpad=3);ax.tick_params(labelsize=11,pad=0)
    return fig,ax
fig,ax=axes()
ax.plot_wireframe(xyz[:,:,0],xyz[:,:,1],xyz[:,:,2],rstride=8,cstride=4,color='.2',lw=.4)
ax.plot_wireframe(outer[:,:,0],outer[:,:,1],outer[:,:,2],rstride=8,cstride=4,color='.6',lw=.4)
for i in range(0,len(xyz),24):
    for k in range(0,40,8):
        v=np.stack([xyz[i,k],outer[i,k]]);ax.plot(v[:,0],v[:,1],v[:,2],c='.5',lw=.4)
save(fig,'cone_grid','inputs/pointwise_sources/cone/surface_geometry_pressure.npz','Subsampled actual wall/outer surfaces and selected straight normal lines, not all normal nodes.')
fig,ax=axes();norm=Normalize(0,10*np.ceil(pbar.max()/10));cmap=mpl.colormaps['viridis']
ax.plot_surface(xyz[:,:,0],xyz[:,:,1],xyz[:,:,2],facecolors=cmap(norm(pbar)),rstride=1,cstride=1,
                shade=False,linewidth=0,antialiased=False,rasterized=True)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.88,.22,.035,.60]))
cb.set_label(r'$p_w/p_\infty$',fontsize=14,labelpad=5);cb.ax.tick_params(labelsize=11)
save(fig,'cone_pressure_surface','inputs/pointwise_sources/cone/surface_geometry_pressure.npz','Numerical colorbar refers to this recovered field, not an inferred scale for the old screenshot. Velocity slice removed.')
p=R/'revision/pointwise_figure_assets.json';record=json.loads(p.read_text(encoding='utf-8'))
record['assets']=[a for a in record['assets'] if not any(a['stem']==b['stem'] for b in assets)]+assets
p.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(assets=[a['stem'] for a in assets],representation=checks),ensure_ascii=True,indent=2))
