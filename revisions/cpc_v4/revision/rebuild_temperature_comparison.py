"""Geometry-calibrated, source-resolved isotherms; no CFD-dependent registration."""
from pathlib import Path
import sys, json, hashlib, csv
R = Path(__file__).resolve().parents[1]
sys.path.insert(0, r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0, str(R/'revision'))
import numpy as np
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pointwise_plot_style import apply, COLORS

source = R/'inputs/reference_comparison/zhong1998_figure16.png'
im = np.array(Image.open(source).convert('L'))
out = R/'results/temperature_comparison_rebuilt'
out.mkdir(exist_ok=True)
figout = R/'figures_new/short_completion'
# ONLY the lower Zhong half is calibrated. The upper half is another method.
oy = np.arange(970, 1240)
ox = np.array([np.flatnonzero(im[y, :375] < 128)[-1] for y in oy])
shear, intercept = np.polyfit(oy, ox, 1)
axis_centres = np.array([np.flatnonzero(im[635:647, x] < 128).mean()+635
                         for x in range(10, 93)])
axis_y = float(np.median(axis_centres))
wy = np.arange(650, 867)
wx = np.array([np.flatnonzero(im[y, :375] < 128)[-1] for y in wy])
dx = wx-shear*wy-intercept
dy = axis_y-wy
coeff = np.linalg.lstsq(np.c_[dx**2, dy**2], np.ones(len(wx)), rcond=None)[0]
sx, sy = 1/np.sqrt(coeff)
wall_error = np.sqrt(coeff[0]*dx**2+coeff[1]*dy**2)-1

def physical(p):
    p = np.asarray(p)
    return np.c_[1+(p[:, 0]-shear*p[:, 1]-intercept)/sx,
                 (axis_y-p[:, 1])/sy]

# Coarse guides identify source ink, not a fitted CFD solution. Source labels
# D,B,9,7 mean T/Tinf=7.25,6.75,6.25,5.75 (see the original figure key).
guides = {
  7.5: [[61,641],[62,652],[67,663],[75,673],[85,678],[92,676],[94,668],[94,655],[94,642]],
  7.25: [[8,701],[20,714],[35,726],[44,733],[58,741],[72,747],[88,749],[103,746],[110,739],[110,724]],
  6.75: [[28,811],[50,821],[75,829],[100,833],[120,831],[139,823],[144,819]],
  6.25: [[57,887],[80,898],[110,904],[135,905],[155,900],[170,889],[178,874],[180,857],[178,839],[173,825]],
  5.75: [[95,958],[120,968],[145,972],[167,974],[190,970],[209,959],[220,945],[226,930],[228,910],[226,891],[220,870],[209,849],[196,832]],
}

def basis(t, degree, knots):
    b = ((t[:, None] >= knots[:-1]) & (t[:, None] < knots[1:])).astype(float)
    for k in range(1, degree+1):
        z = np.zeros((len(t), len(knots)-k-1))
        for j in range(z.shape[1]):
            a, c = knots[j+k]-knots[j], knots[j+k+1]-knots[j+1]
            if a > 0: z[:, j] += (t-knots[j])/a*b[:, j]
            if c > 0: z[:, j] += (knots[j+k+1]-t)/c*b[:, j+1]
        b = z
    b[t == knots[-1], -1] = 1
    return b

def reconstruct(anchors):
    anchors = np.asarray(anchors, float)
    al = np.r_[0, np.cumsum(np.linalg.norm(np.diff(anchors, axis=0), axis=1))]
    t = np.linspace(0, al[-1], int(al[-1])+1)
    guide = np.c_[np.interp(t, al, anchors[:, 0]), np.interp(t, al, anchors[:, 1])]
    tangent = np.gradient(guide, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    normal = np.c_[-tangent[:, 1], tangent[:, 0]]
    offset = np.linspace(-7, 7, 57)
    ink_points, valid, widths = [], [], []
    for g, n in zip(guide, normal):
        candidates = g+offset[:, None]*n
        xy = np.rint(candidates).astype(int)
        dark = im[xy[:,1], xy[:,0]] < 128
        ids = np.flatnonzero(dark)
        runs = np.split(ids, np.flatnonzero(np.diff(ids)>1)+1) if len(ids) else []
        runs = [r for r in runs if len(r) and len(r)*.25 <= 8]
        if runs:
            run = min(runs, key=lambda r: abs(offset[r].mean()))
            delta = offset[run].mean()
            ink_points.append(g+delta*n); valid.append(True); widths.append(len(run)*.25)
        else:
            ink_points.append(g); valid.append(False); widths.append(0)
    p = np.asarray(ink_points); valid = np.asarray(valid)
    # A parametric cubic centreline with one knot per ~12 source pixels.
    # Fit is robust to letter glyphs; near-wall unresolved portions are omitted.
    knots = np.r_[np.repeat(t[0],4), np.arange(12,t[-1]-6,12), np.repeat(t[-1],4)]
    b = basis(t,3,knots)
    weights = valid.astype(float)
    for _ in range(7):
        smooth = np.diff(np.eye(b.shape[1]),n=2,axis=0)
        co = np.linalg.lstsq(np.vstack([b*weights[:,None], .12*smooth]),
                            np.vstack([p*weights[:,None], np.zeros((len(smooth),2))]),rcond=None)[0]
        q = b@co
        err = np.linalg.norm(q-p,axis=1)
        weights = valid*np.minimum(1,1.1/np.maximum(err,1e-9))
    tq = np.linspace(0,t[-1],int(t[-1]*2)+1)
    curve = basis(tq,3,knots)@co
    kept = valid & (err < 2)
    return curve, p, kept, dict(source_samples=int(valid.sum()),
      retained_samples=int(kept.sum()),
      retained_centreline_rms_pixels=float(np.sqrt(np.mean(err[kept]**2))),
      retained_max_error_pixels=float(np.max(err[kept])),
      note='Single-source raster centreline reconstruction; text glyphs are robustly excluded; unresolved near-wall portions are omitted.')

curves={}; records={}
for level, anchors in guides.items():
    p, points, kept, record = reconstruct(anchors)
    curves[level] = p
    records[str(level)] = record
    data = np.c_[p,physical(p)]
    with (out/f'reference_T_{level:g}.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['pixel_x','pixel_y','x_minus_nose_over_R','y_over_R']);w.writerows(data)

mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom',
 'mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic',
 'pdf.fonttype':42,'svg.fonttype':'none'})
# Native-image overlay is mandatory QA, separate from the publication plot.
fig,ax=plt.subplots(figsize=(5,8.7));ax.imshow(im,cmap='gray');ax.set_xlim(0,365);ax.set_ylim(1010,630)
for level,p in curves.items():
    ax.plot(p[:,0],p[:,1],lw=1,color=COLORS['secondary'])
    ax.text(p[len(p)//3,0],p[len(p)//3,1]-4,f'{level:g}',color=COLORS['primary'],fontsize=9)
ax.plot(wx,wy,color='#159947',lw=.8)
fig.tight_layout();fig.savefig(out/'native_trace_check.png',dpi=220);plt.close(fig)

field=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
fig,ax=plt.subplots(figsize=(5.1,4.3));fig.subplots_adjust(left=.17,right=.97,bottom=.17,top=.86)
levels=sorted(guides)
cs=ax.contour(field['X'],field['Y'],field['T'],levels=levels,
              colors=COLORS['secondary'],linewidths=1.05,linestyles='-')
for level,p in curves.items():
    q=physical(p); ax.plot(q[:,0],q[:,1],color=COLORS['primary'],ls=(0,(4,2.6)),lw=.9)
# Exactly the known physical wall, not the scanned thick merged contour band.
ang=np.linspace(0,np.pi/2,300);wxp=1-np.cos(ang);wyp=-np.sin(ang)
ax.fill_between(wxp,wyp,0,color='#f2f2f2',zorder=3)
ax.plot(wxp,wyp,color='#222222',lw=.9,zorder=4)
ax.plot(field['X'][:,-1],field['Y'][:,-1],color='#777777',lw=.65,zorder=1)
ax.set_xlim(-.54,1.01);ax.set_ylim(-1.50,.015);ax.set_aspect('equal')
ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$')
ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([0,-.5,-1,-1.5])
ax.legend([Line2D([],[],color=COLORS['secondary']),Line2D([],[],color=COLORS['primary'],ls='--')],
          ['Present','Zhong (1998)'],loc='lower left',bbox_to_anchor=(0,1.025),ncol=2,borderaxespad=0,frameon=False)
# One direct value per contour pair. The close reference/present lines share it.
for level, pos in {7.5:(-.165,-.05),7.25:(-.13,-.40),6.75:(-.12,-.77),
                   6.25:(.07,-1.10),5.75:(.22,-1.37)}.items():
    ax.text(*pos,f'{level:.2f}',ha='center',va='center',fontsize=8.5,zorder=5)
ax.text(.65,-.27,r'$T/T_\infty$',ha='center',va='center',fontsize=11,zorder=5)
ax.annotate('Shock',xy=(-.44,-.60),xytext=(-.31,-.57),fontsize=8,
            ha='left',va='center',color='#666666',arrowprops={'arrowstyle':'-','lw':.6,'color':'#777777'})
style=apply(fig,.65)
for ext in ['png','pdf','svg']:
    fig.savefig(figout/('cylinder_temperature_overlay.'+ext),dpi=360,bbox_inches='tight',pad_inches=.06)
plt.close(fig)

record=dict(status='AWAITING_NATIVE_AND_PUBLICATION_VISUAL_QA',
 source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
 source='Zhong (1998), Fig.16, lower half only; upper half belongs to Kopriva and is excluded',
 contour_levels=levels,manual_source_guides=guides,centreline_reconstruction=records,
 registration=dict(flow_axis_pixel_y=axis_y,outlet_shear=float(shear),outlet_intercept=float(intercept),
   x_pixels_per_radius=float(sx),y_pixels_per_radius=float(sy),
   wall_radial_rms_source_pixels=float(np.sqrt(np.mean(wall_error**2))*np.mean([sx,sy])),
   wall_radial_max_source_pixels=float(np.max(abs(wall_error))*np.mean([sx,sy])),
   transform='X=1+(pixel_x-outlet_shear*pixel_y-outlet_intercept)/sx;Y=(axis_y-pixel_y)/sy',
   policy='One affine scan calibration from lower-half geometry only. No per-isotherm shifts, no alignment to present contours.'),
 image_reading_precision_is_not_experimental_uncertainty=True,
 purpose='Qualitative source-resolved isotherm comparison; no quantitative temperature-field norm inferred from a scanned figure',
 original_cfd_arrays_modified=False,production_runs_launched=False,style=style)
(out/'manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(record['registration'],indent=2));print(json.dumps(records,indent=2))
