"""Restore original image previews and audit the cone/reference correspondence.

Preview only: no manuscript, solver, accepted figure or archived data is changed.
"""
from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path[:0]=['F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages',str(R/'revision')]
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from pointwise_plot_style import apply,COLORS
import fitz

O=R/'figures_new/cone_review_preview';O.mkdir(exist_ok=True)
D=R/'results/cone_reference_correspondence';D.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','svg.fonttype':'none','pdf.fonttype':42})

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def save(fig,name):
 for ext in ['pdf','svg','png']:fig.savefig(O/(name+'.'+ext),dpi=260,bbox_inches='tight',pad_inches=.05)
 plt.close(fig)

# Figure contract: original images provide geometry/flow context; pressure panels
# diagnose source correspondence, never claim matched-geometry validation.
contract=dict(backend='Python',archetype='image plate + quantitative diagnostic',
 claim='Restore original visual context and expose the 7-degree archive versus 5-degree reference mismatch.',
 panels={'original':'Unmodified grid and complete contour screenshot including both original numerical colour scales.',
 'a_b':'Native archived pressure distributions and independently digitized Li Figure 3 solid lines.',
 'c':'Windward-minus-leeward differences from each source separately; different cone geometry explicitly labelled.'},
 exports=['PDF','editable SVG','PNG'],font='Times New Roman',
 risks=['Different cone half-angles preclude a numerical validation-error claim.','Pixel reading precision is not experimental uncertainty.'],
 preview_only=True)
dump(D/'figure_contract.json',contract)

protected=[R/'cpc_new_CPCstyle_CPC_v4.tex',R/'inputs/pointwise_sources/cone/surface_geometry_pressure.npz',
 R/'results/pointwise_short/plot_curves.npz',R/'inputs/reference_reextraction/li2008_figure3.png',
 R/'Figure/mesh_M6A1.png',R/'Figure/Contour_M6A1.png']
before={p.relative_to(R).as_posix():sha(p) for p in protected}

fig,axs=plt.subplots(1,2,figsize=(7.0,3.45),gridspec_kw={'width_ratios':[1,1.12]})
for ax,name,label in zip(axs,['mesh_M6A1.png','Contour_M6A1.png'],['(a)','(b)']):
 ax.imshow(Image.open(R/'Figure'/name));ax.axis('off')
 ax.text(.5,-.035,label,transform=ax.transAxes,ha='center',va='top',fontsize=11)
fig.subplots_adjust(left=0,right=1,top=.99,bottom=.07,wspace=.04)
save(fig,'cone_original_restored_preview')

field=np.load(R/'inputs/pointwise_sources/cone/surface_geometry_pressure.npz')['wall']
old=np.load(R/'results/pointwise_short/plot_curves.npz')
matches=json.loads((R/'results/pointwise_short/cone_field_curve_match.json').read_text(encoding='utf8'))['curve_matches']
geometry={}
for name,k in [('leeward',0),('windward',20)]:
 xyz=field[1:,k,:3];rad=np.linalg.norm(xyz[:,1:],axis=1)
 nose=xyz[:20,0];r=rad[:20]
 c=np.linalg.lstsq(np.column_stack([2*nose,np.ones(len(nose))]),nose*nose+r*r,rcond=None)[0]
 rn=float(np.sqrt(c[1]+c[0]**2))
 slope,intercept=np.polyfit(xyz[100:,0],rad[100:],1)
 angle=float(np.degrees(np.arctan(slope)))
 error=float(np.max(abs(rad[100:]-slope*xyz[100:,0]-intercept)))
 assert abs(angle-7)<1e-4 and abs(rn-1)<1e-5 and error<1e-6
 pre=old['cone_'+name+'_present']
 p_error=float(np.max(abs(50.4*field[1:,k,3]-pre[:,1])))
 geometry[name]=dict(half_angle_deg=angle,nose_radius=rn,radial_fit_max_error=error,
     physical_rows='1 through 200; row 0 is polar ghost',circumferential_column=k,
     field_to_archived_pressure_max_abs_difference=p_error,
     field_to_archived_pressure_relative_max_error=matches[name]['pressure_scaled_max_error'])

source=Path('F:/article/博士/cpc/cpc_new_CX/cpc_new/source_blunt_cone.pdf')
with fitz.open(source) as pdf:
 conditions=pdf[1].get_text();start=conditions.index('II.')
 conditions=conditions[start:]
 validation=pdf[3].get_text();start=validation.index('III.')
 validation=validation[start:validation.index('B.\nComparison with the Axisymmetrical')]
(D/'Li2008_conditions_and_figure3_text.txt').write_text(conditions+'\n\n'+validation,encoding='utf8')

# Extend extraction to the shared, readable full Figure 3 range; all fitting is
# in source-image coordinates and does not use present-solver pressure values.
a=np.array(Image.open(R/'inputs/reference_reextraction/li2008_figure3.png').convert('L'))
cal=json.loads((R/'inputs/reference_reextraction/li2008_reextraction_manifest.json').read_text(encoding='utf8'))['axis_calibration']
def basis(t,knots):
 b=((t[:,None]>=knots[:-1])&(t[:,None]<knots[1:])).astype(float)
 for degree in range(1,4):
  z=np.zeros((len(t),len(knots)-degree-1))
  for j in range(z.shape[1]):
   l=knots[j+degree]-knots[j];r=knots[j+degree+1]-knots[j+1]
   if l>0:z[:,j]+=(t-knots[j])/l*b[:,j]
   if r>0:z[:,j]+=(knots[j+degree+1]-t)/r*b[:,j+1]
  b=z
 b[t==knots[-1],-1]=1
 return b

curves={};fitchecks={}
for name in ['leeward','windward']:
 c=cal[name];x0=c['x_origin'];scale=c['pixels_per_s']
 xx=np.arange(int(x0+12),int(x0+3.55*scale))
 low,high=50,945;cost=(a[low:high+1,xx].astype(float)/255)**2*20
 height=cost.shape[0];back=np.zeros((len(xx),height),np.uint8)
 val=np.full(height,np.inf);val[:120]=cost[:120,0]
 for i in range(1,len(xx)):
  cand=np.stack([val if shift==0 else np.r_[np.full(shift,np.inf),val[:-shift]]+.025*shift*shift for shift in range(7)])
  selected=np.argmin(cand,axis=0);val=np.take_along_axis(cand,selected[None,:],axis=0)[0]+cost[:,i];back[i]=selected
 ends=np.arange(880-low,height);y=int(ends[np.argmin(val[ends])]);ys=np.empty(len(xx));ys[-1]=y+low
 for i in range(len(xx)-1,0,-1):y-=int(back[i,y]);ys[i-1]=y+low
 for i,x in enumerate(xx):
  j=int(ys[i]);lo=j;hi=j
  while lo>low and a[lo-1,x]<170:lo-=1
  while hi<high and a[hi+1,x]<170:hi+=1
  if hi-lo<=14 and a[j,x]<170:
   weights=255-a[lo:hi+1,x].astype(float);ys[i]=np.dot(np.arange(lo,hi+1),weights)/weights.sum()
 transition=x0+1.6*scale
 interior=np.unique(np.r_[np.arange(xx[0]+40,transition,40),np.arange(transition+180,xx[-1]-90,180),x0+np.array([1.40,1.46,1.49,1.52,1.58])*scale])
 knots=np.r_[np.repeat(xx[0],4),interior,np.repeat(xx[-1],4)]
 b=basis(xx,knots);reg=np.diff(np.eye(b.shape[1]),n=2,axis=0);weights=np.ones(len(xx))
 for _ in range(8):
  co=np.linalg.lstsq(np.vstack([b*weights[:,None],.035*reg]),np.r_[ys*weights,np.zeros(len(reg))],rcond=None)[0]
  fitted=b@co;err=fitted-ys;weights=np.minimum(1,1/np.maximum(abs(err),1e-8))
 s=(xx-x0)/scale;p=c['pressure_per_pixel']*fitted+c['pressure_intercept']
 curves[name]=dict(s=s,p=p,source_x=xx,source_y=fitted,raw_source_y=ys)
 fitchecks[name]=dict(s_min=float(s[0]),s_max=float(s[-1]),fit_rms_source_pixels=float(np.sqrt(np.mean(err*err))),fit_max_source_pixels=float(max(abs(err))))
 with (D/('Li2008_'+name+'_fullrange.csv')).open('w',newline='',encoding='utf8') as f:
  writer=csv.writer(f);writer.writerow(['s_over_rn','p_over_pinf','source_x','source_y_fit','source_y_trace']);writer.writerows(zip(s,p,xx,fitted,ys))

# Correspondence overlay: native Figure 3 panels and fitted traces, unchanged axes.
fig,ax=plt.subplots(figsize=(12.5,4.7));ax.imshow(a,cmap='gray',vmin=0,vmax=255)
for name,color in [('leeward',COLORS['primary']),('windward',COLORS['secondary'])]:
 d=curves[name];ax.plot(d['source_x'],d['source_y'],color=color,lw=.65)
ax.axis('off');fig.subplots_adjust(left=0,right=1,top=1,bottom=0)
save(fig,'Li2008_figure3_fullrange_trace_overlay')

# Clean shared legend, same x/y limits, no residual subpanels. These curves
# are explicitly diagnostic since no matched 5-degree archive was recovered.
fig=plt.figure(figsize=(7.0,5.6));gs=fig.add_gridspec(2,4,left=.11,right=.98,bottom=.13,top=.82,hspace=.63,wspace=.95)
axes=[fig.add_subplot(gs[0,:2]),fig.add_subplot(gs[0,2:]),fig.add_subplot(gs[1,1:3])]
for ax,name,letter in zip(axes[:2],['leeward','windward'],'ab'):
 v=old['cone_'+name+'_present'];c=curves[name]
 ax.plot(v[:,0],v[:,1],color=COLORS['secondary'],label=r'Archive ($\theta_h=7^\circ$)')
 ax.plot(c['s'],c['p'],color=COLORS['primary'],ls='--',label=r'Li et al. ($\theta_h=5^\circ$)')
 ax.set_ylim(0,50);ax.set_yticks([0,10,20,30,40,50]);ax.set_ylabel(r'$p_w/p_\infty$')
 ax.text(.5,-.37,'('+letter+') '+name.capitalize(),transform=ax.transAxes,ha='center',fontsize=9)
s=old['cone_leeward_present'][:,0];assert np.array_equal(s,old['cone_windward_present'][:,0])
native=old['cone_windward_present'][:,1]-old['cone_leeward_present'][:,1]
common=np.linspace(max(curves[n]['s'][0] for n in curves),min(curves[n]['s'][-1] for n in curves),400)
delta=np.interp(common,curves['windward']['s'],curves['windward']['p'])-np.interp(common,curves['leeward']['s'],curves['leeward']['p'])
axes[2].plot(s,native,color=COLORS['secondary']);axes[2].plot(common,delta,color=COLORS['primary'],ls='--')
axes[2].set_ylim(0,1.8);axes[2].set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$')
axes[2].text(.5,-.37,'(c) Windward minus leeward',transform=axes[2].transAxes,ha='center',fontsize=9)
for ax in axes:
 ax.set_xlim(0,3.6);ax.set_xticks([0,1,2,3]);ax.set_xlabel(r'$s/r_n$');ax.grid(False)
legend=fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.54,.97),frameon=False)
fig.text(.54,.865,'Different cone geometries: source check, not validation',ha='center',fontsize=10)
apply(fig,1)
save(fig,'cone_pressure_correspondence_diagnostic')
np.savez_compressed(D/'diagnostic_plot_data.npz',native_s=s,native_difference=native,reference_s=common,reference_difference=delta,
 **{name+'_'+key:value for name,c in curves.items() for key,value in c.items()})

report=dict(status='GEOMETRY_MISMATCH_CONFIRMED_PREVIEW_ONLY',reference=dict(doi='10.2514/1.37305',half_angle_deg=5,source_pdf_sha256=sha(source),conditions_pdf_page=2,figure3_pdf_page=4,left_panel='leeward',right_panel='windward',solid_line='Li current simulation',open_circles='another shock-fitting code'),
 archive_geometry=geometry,spherical_to_conical_arc_location_over_rn=dict(archive_7deg=float(np.pi/2-np.deg2rad(7)),Li_5deg=float(np.pi/2-np.deg2rad(5))),
 original_images_restored_in_preview=True,original_colour_bars_retained=True,reference_fit=fitchecks,
 matched_5deg_converged_result_found=False,search_scope='Historical cone results, paper working copies and baseline/example metadata. The 5-degree Config and warm start are not accepted converged results.',
 quantitative_validation_claims_withdrawn_for_review=['cone table RRE 0.481/0.552 percent','pressure-difference 2.6/2.7 percent interpreted as solver validation'],
 pending_comment='R1.9a: directly comparing pressure differences requires matched geometry.',
 manuscript_replaced=False,solver_modified=False,production_runs_launched=False,protected_sha256=before,
 decision='Do not shift reference curves or alter CFD data to remove a geometry difference. Keep original images as qualitative context; recover/compute matched 5-degree data before making validation claims.')
for path,expected in before.items():assert sha(R/path)==expected,path
dump(D/'audit.json',report)
notes='''钝锥图复核与预览说明

第一张：已使用原来的网格图和原来的云图生成恢复预览；未修改两张原图片像素。原云图两组数字色标完整保留，分别标为U和P，不能擅自改写成p_w/p_inf色标。
第二张：移除两幅灰色残差小图，统一范围、字体、线宽和图例；逐面板对应Li文献图3左背风/右迎风，提取实线而非将另一程序的空心圆误认作Li结果。读图范围延至约3.55；独立原图叠加核对文件同时提供。

关键发现：可恢复三维场直锥段实测半锥角7.0000002度，圆头半径约1；Li文献第二节明确5度。现用200点壁压曲线与该7度场匹配。球锥连接处的s/r_n分别约1.44862和1.48353，本身就不同。
所以预览中明确将两组标为7度归档场和5度文献，仅是来源诊断图，不能作为同构型的定量验证图。原来的小于1%及2.6%差异虽能对这两组曲线算出，但不能据此声称同构型验证完成。
在已定位目录中尚未找到已验收的5度配套结果。5度Config和旧重启初值不等于已经验收的5度结果。既有11-case计划中C01是5度共同基流，真实验收后可补这项比较，当前未启动；无需为了本发现盲目新增一整组case。

本轮只出恢复/诊断预览及审计记录，未覆盖论文PDF或主LaTeX，先保留可审阅图。当前旧版论文中的钝锥同构型验证说法须据此修正，不能直接作为投稿定稿。
'''
(D/'核对说明_中文.txt').write_text(notes,encoding='utf8')
dump(R/'revision/cone_figure_current_preview.json',dict(preview_only=True,paper_replaced=False,original_preview='figures_new/cone_review_preview/cone_original_restored_preview.png',
 diagnostic_preview='figures_new/cone_review_preview/cone_pressure_correspondence_diagnostic.png',source_overlay='figures_new/cone_review_preview/Li2008_figure3_fullrange_trace_overlay.png',
 audit='results/cone_reference_correspondence/audit.json',status=report['status'],matched_geometry_validation_pending=True))
print(json.dumps(dict(status=report['status'],half_angle=[geometry[n]['half_angle_deg'] for n in geometry],reference_half_angle=5,original_preview='cone_original_restored_preview.png',diagnostic_preview='cone_pressure_correspondence_diagnostic.png',protected_inputs_unchanged=True),ensure_ascii=False))
