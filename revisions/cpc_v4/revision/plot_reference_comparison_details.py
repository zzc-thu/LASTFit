from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import fitz,numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from pointwise_plot_style import apply,COLORS
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','pdf.fonttype':42,'svg.fonttype':'none'})
out=R/'figures_new/short_completion';src=R/'inputs/reference_comparison';src.mkdir(exist_ok=True)
pdf=Path(r'F:/article/博士/cpc/cpc_new_CX/cpc_new/source_zhong1998.pdf')
reference=src/'zhong1998_figure16.png';provenance=src/'zhong1998_figure16_provenance.json'
if not reference.exists():
    doc=fitz.open(pdf);raw=doc.extract_image(169);assert raw['width']==568 and raw['height']==1265
    reference.write_bytes(raw['image'])
# The lower half is Zhong's 80x60 numerical result. Preserve pixels/geometry;
# crop only the upper comparison and the printed legend (levels are stated).
crop=(0,638,375,1265);ref=np.asarray(Image.open(reference).convert('L').crop(crop))
meta=dict(primary_source=str(pdf),pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest() if pdf.exists() else json.loads(provenance.read_text(encoding='utf-8'))['pdf_sha256'],page_1based=33,printed_page=694,
          figure=16,image_xref=169,native_shape=[568,1265],crop_box_pixels=crop,
          content='Lower-half fifth-order Zhong numerical contours on 80x60 grid, not experimental data',
          levels=np.arange(4.25,7.501,.25).tolist(),adjustments='Crop only; no geometric warp or intensity adjustment',
          inference='Qualitative matched-isotherm comparison only; no digitized temperature-profile or standoff error')
meta['image_sha256']=hashlib.sha256(reference.read_bytes()).hexdigest()
if provenance.exists():
    saved=json.loads(provenance.read_text(encoding='utf-8'))
    if 'image_sha256' in saved:assert saved['image_sha256']==meta['image_sha256']
provenance.write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
a=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz');lev=np.arange(4.25,7.501,.25)
fig=plt.figure(figsize=(6.2,3.6));ax=fig.add_axes([.08,.17,.35,.76]);rx=fig.add_axes([.53,.17,.30,.76])
cf=ax.contourf(a['X'],a['Y'],a['T'],levels=lev,cmap='viridis',extend='both')
ax.contour(a['X'],a['Y'],a['T'],levels=lev,colors='black',linewidths=.35)
ax.plot(a['X'][:,0],a['Y'][:,0],color='black');ax.plot(a['X'][:,-1],a['Y'][:,-1],color='black',ls='--')
ax.set_xlim(-.52,1.05);ax.set_ylim(-2.5,0);ax.set_aspect('equal');ax.set_xlabel(r'$(x-x_n)/R$');ax.set_ylabel(r'$y/R$');ax.set_title('Released checkpoint')
rx.imshow(ref,cmap='gray',vmin=0,vmax=255);rx.set_axis_off();rx.set_title('Zhong (1998)')
cb=fig.colorbar(cf,cax=fig.add_axes([.91,.18,.025,.73]),ticks=[4.25,5,6,7,7.5]);cb.set_label(r'$T/T_\infty$')
style=apply(fig,.52)
for ext in ['pdf','svg','png']:fig.savefig(out/('cylinder_temperature_reference.'+ext),dpi=360,bbox_inches='tight',pad_inches=.07)
plt.close(fig)
d=np.load(R/'results/reference_comparison_details/reference_difference_curves.npz')
fig,ax=plt.subplots(figsize=(5.2,2.8));fig.subplots_adjust(left=.16,right=.98,bottom=.24,top=.94)
ax.plot(d['cone_s'],d['cone_present_difference'],color=COLORS['secondary'],label='Present')
ax.plot(d['cone_s'],d['cone_reference_difference'],color=COLORS['primary'],ls='--',marker='o',ms=2.4,mfc='white',label='Li et al.')
ax.set_xlabel(r'$s/r_n$');ax.set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$');ax.grid(True);ax.legend(frameon=False);ax.set_xlim(0,3.3)
apply(fig,.65)
for ext in ['pdf','svg','png']:fig.savefig(out/('cone_windward_minus_leeward.'+ext),dpi=360,bbox_inches='tight',pad_inches=.07)
plt.close(fig)
(R/'revision/reference_details_figure_manifest.json').write_text(json.dumps(dict(backend='Python',cylinder_reference=meta,
 numerical_pressure_differences='results/reference_comparison_details/analysis.json',new_experimental_error_analysis=False,
 temperature_derivative_plate_withdrawn=True,production_flow_recomputed=False),ensure_ascii=False,indent=2),encoding='utf-8')
print('Source-grounded reference comparison figures prepared; no solver run')
