"""Plot raw published pixels in common coordinates; no trace smoothing."""
from pathlib import Path
import sys,json
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Affine2D
from matplotlib.colors import ListedColormap,to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from diagnose_temperature_coordinate_registration import native_map

OUT=R/'results/temperature_registration_diagnosis'
FIG=R/'figures_new/short_completion'

def main():
    d=json.loads((OUT/'diagnosis.json').read_text(encoding='utf8'))
    im=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    plt.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'stix','pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axs=plt.subplots(1,3,figsize=(13.4,4.8),constrained_layout=True)
    colors=dict(Kopriva='#185ac8',Zhong='#14836d')
    for name in ['Kopriva','Zhong']:
        g=native_map(d['geometry'][name]['existing_registration'],name)
        m,a=g['outlet_shear'],g['flow_axis_slope']
        rx,ry=g['x_pixels_per_radius'],g['y_pixels_per_radius']
        s=-1. if name=='Kopriva' else 1.
        trans=Affine2D.from_values(1/rx,s*a/ry,-m/rx,-s/ry,
            1-g['outlet_intercept']/rx,s*(g['flow_axis_pixel_y']-50*a)/ry)
        row=0 if name=='Kopriva' else 1
        axs[row].imshow(im,cmap='gray',vmin=0,vmax=255,interpolation='nearest',transform=trans+axs[row].transData)
        # Tint raw black pixels only; white source pixels are transparent.
        # The numerical array and its native sampling are not modified.
        cmap=ListedColormap([(*to_rgb(colors[name]),.58),(*to_rgb(colors[name]),0.)])
        axs[2].imshow(im,cmap=cmap,vmin=0,vmax=255,interpolation='nearest',transform=trans+axs[2].transData)
    field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    axs[2].contour(field['X'],field['Y'],field['T'],levels=np.arange(4.25,7.501,.25),colors='#ce3b30',linewidths=.8)
    for i,ax in enumerate(axs):
        phi=np.linspace(0,np.pi/2,500)
        ax.plot(1-np.cos(phi),-np.sin(phi),color='#222222',lw=.7)
        ax.set_xlim(.45,1.015);ax.set_ylim(-1.37,-.925)
        ax.set_aspect('equal');ax.set_xticks([.5,.75,1]);ax.set_yticks([-1,-1.15,-1.3])
        ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
        ax.tick_params(direction='in',top=True,right=True)
        ax.set_title(['Upper panel: raw original pixels','Lower panel: raw original pixels','Both raw panels + unchanged calculation'][i],fontsize=11)
        ax.axvline(1,color='#555555',lw=.6)
    axs[2].legend(handles=[Line2D([],[],color='#ce3b30',lw=1,label='Present'),
        Patch(facecolor=colors['Kopriva'],alpha=.58,label='Kopriva: original ink'),
        Patch(facecolor=colors['Zhong'],alpha=.58,label='Zhong: original ink')],fontsize=8,loc='lower left')
    for ext in ['png','pdf']:
        fig.savefig(FIG/f'temperature_registration_raw_pixel_overlay.{ext}',dpi=260,bbox_inches='tight',pad_inches=.08)
    fig.set_size_inches(11.6,8.4)
    for ax in axs:
        ax.set_xlim(-.54,1.015);ax.set_ylim(-2.70,.015)
        ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([0,-.5,-1,-1.5,-2,-2.5])
        ax.title.set_fontsize(9)
    axs[2].legend(handles=[Line2D([],[],color='#ce3b30',lw=1,label='Present'),
        Patch(facecolor=colors['Kopriva'],alpha=.58,label='Kopriva: original ink'),
        Patch(facecolor=colors['Zhong'],alpha=.58,label='Zhong: original ink')],fontsize=7,loc='upper right')
    for ext in ['png','pdf']:
        fig.savefig(FIG/f'temperature_registration_raw_fullfield_overlay.{ext}',dpi=230,bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
    print('Original untraced pixels displayed with existing fixed geometry maps.')

if __name__=='__main__':main()
