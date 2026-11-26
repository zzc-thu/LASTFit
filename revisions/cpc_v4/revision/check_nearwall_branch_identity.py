"""Compare level identities and broad directions on unwarped source pixels."""
from pathlib import Path
import sys,json
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
meta=json.loads((R/'results/temperature_transition_review/crossvalidation.json').read_text(encoding='utf8'))
panel=meta['panels']['Zhong'];g=panel['independent_geometry_registration'];z=np.load(R/panel['native_source_file'])
f=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
fig0,ax0=plt.subplots();cs=ax0.contour(f['X'],f['Y'],f['T'],levels=[6.,6.25,6.5]);plt.close(fig0)
source=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
fig,axs=plt.subplots(3,2,figsize=(10,10),constrained_layout=True)
for row,(level,segments) in enumerate(zip(cs.levels,cs.allsegs)):
    key=next(k for k,e in panel['branch_assignment'].items() if e['level']==level and e['branch']=='shock_facing')
    p=z[key]
    for col in range(2):
        ax=axs[row,col];ax.imshow(source,cmap='gray',interpolation='nearest')
        ax.plot(p[:,0],p[:,1],c='#16bce8',lw=.9,label='Old source path')
        if col:
            for part in segments:
                rhs=np.c_[g['x_pixels_per_radius']*(part[:,0]-1)+g['outlet_intercept'],
                    g['y_pixels_per_radius']*part[:,1]-g['flow_axis_pixel_y']+50*g['flow_axis_slope']]
                native=np.linalg.solve(np.array([[1,-g['outlet_shear']],[g['flow_axis_slope'],-1]]),rhs.T).T
                ax.plot(native[:,0],native[:,1],c='#f0523a',lw=.8,label='Present trend')
        ax.set(xlim=(140,218),ylim=(866,770),title=f'T/Tinf={level:.2f}: '+('source tracing' if not col else 'present trend overlay'))
        ax.set_aspect('equal')
fig.savefig(R/'figures_new/short_completion/temperature_nearwall_branch_identity.png',dpi=230);plt.close(fig)
