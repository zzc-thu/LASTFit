"""Preserve and compare a recovered nose-domain field; no solver execution."""
from pathlib import Path
import sys,json,hashlib,shutil,csv
R=Path(__file__).resolve().parents[1]
sys.path[:0]=['F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages',str(R/'revision')]
from search_five_degree_cone_results import reader
from pointwise_plot_style import apply,COLORS
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

S=Path('E:/code/SF_3D/singular_M6A1');C=R/'results/five_degree_deep_search/recovered_nose5_30x101x40'
O=R/'figures_new/five_degree_deep_search';C.mkdir(exist_ok=True);O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(path,v):path.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')

def main():
 protected={str(p.relative_to(R)):sha(p) for p in [R/'cpc_new_CPCstyle_CPC_v4.tex',R/'output/pdf/manuscript_v4_original_cone_restored.pdf']}
 index=S/'Result_00000240.pvts';whole,pieces=reader.parse_pvts(index)
 assert whole==[0,30,1,101,1,41]
 wall=np.zeros((31,41,6));count=np.zeros((31,41),int);updates=[];source_files=[]
 field=C/'source_field';field.mkdir(exist_ok=True)
 shutil.copy2(index,field/index.name)
 for piece in pieces:
  p=S/piece['source'];e,a=reader.read_vts_piece(p,['P','T','Rho','dU1','dU2','dU3','dU4','dU5'])
  ii=slice(e[0],e[1]+1);kk=slice(e[4]-1,e[5]);v=np.stack([a[n][:,0,:] for n in ['X','Y','Z','P','T','Rho']],axis=-1)
  wall[ii,kk]+=v;count[ii,kk]+=1
  updates.append({name:float(np.max(abs(a[name][1:-1,1:-1,1:-1]))) for name in ['dU1','dU2','dU3','dU4','dU5']})
  source_files.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size));shutil.copy2(p,field/p.name)
  assert sha(field/p.name)==sha(p)
 assert np.all(count>0);wall/=count[:,:,None]
 xyz=wall[1:,:,:3];sphere_defect=float(np.max(abs((xyz[:,:,0]-1)**2+xyz[:,:,1]**2+xyz[:,:,2]**2-1)))
 assert sphere_defect<1e-6
 s=np.arccos(np.clip(1-wall[1:,0,0],-1,1));smax=float(s[-1]);end_theta=float(90-np.rad2deg(smax))
 assert abs(end_theta-5)<1e-4
 scale=50.4;eos=wall[1:,:,4]*wall[1:,:,5]/wall[1:,:,3]
 assert abs(float(np.median(eos))-scale)<1e-4
 curves={name:scale*wall[1:,k,3] for name,k in [('leeward',0),('windward',20)]}
 refs={name:np.loadtxt(R/'results/cone_reference_correspondence'/f'Li2008_{name}_fullrange.csv',delimiter=',',skiprows=1)[:,:2] for name in curves}
 eval_s=np.linspace(.05,1.45,61);metrics={}
 for name,p in curves.items():
  rr=np.interp(eval_s,*refs[name].T);e=np.interp(eval_s,s,p)-rr
  metrics[name]=dict(N=61,range=[.05,1.45],MAE=float(np.mean(abs(e))),RMS=float(np.sqrt(np.mean(e*e))),range_relative_RMS_percent=float(100*np.sqrt(np.mean(e*e))/np.ptp(rr)),max_abs_difference=float(max(abs(e))))
  np.savetxt(C/(name+'_wall_pressure.csv'),np.column_stack([s,p]),delimiter=',',header='s_over_rn,pw_over_pinf',comments='')
 common=np.linspace(max(s[0],max(v[0,0] for v in refs.values())),smax,350)
 ref_d=np.interp(common,*refs['windward'].T)-np.interp(common,*refs['leeward'].T)
 delta=curves['windward']-curves['leeward']
 peaks=dict(candidate_value=float(delta.max()),candidate_s=float(s[np.argmax(delta)]),reference_value=float(ref_d.max()),reference_s=float(common[np.argmax(ref_d)]))
 ed=np.interp(eval_s,s,delta)-(np.interp(eval_s,*refs['windward'].T)-np.interp(eval_s,*refs['leeward'].T))
 metrics['asymmetry']=dict(RMS=float(np.sqrt(np.mean(ed*ed))),max_abs_difference=float(max(abs(ed))))
 np.savez_compressed(C/'wall_and_plot_data.npz',wall=wall,native_s=s,leeward=curves['leeward'],windward=curves['windward'],native_difference=delta,reference_s=common,reference_difference=ref_d,reference_leeward=refs['leeward'],reference_windward=refs['windward'])
 # This uses only the actually recovered domain; the reference is cropped to
 # that common interval and no missing downstream field is extrapolated.
 contract=dict(backend='Python',archetype='quantitative grid',claim='The recovered spherical-nose domain agrees closely with the reference within its actual extent.',
  panels=['leeward pressure','windward pressure','windward minus leeward'],
  source='30 physical streamwise by 101 normal by 40 circumferential nodes; four VTS pieces',
  domain=[float(s[0]),smax],reference='Li2008 Figure3 solid curves independently digitized',
  integrity='No smoothing of the recovered field, no alignment, no adjustment of pressure scale to match the reference, no downstream extrapolation.',
  caveats=['No straight-cone segment exists in this saved domain.','Exact production configuration and full iteration history not yet recovered.','Stored dU fields are not a fresh repaired-operator residual test.'],
  exports=['PDF','SVG editable text','PNG'],font='Times New Roman')
 dump(C/'figure_contract.json',contract)
 mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','svg.fonttype':'none','pdf.fonttype':42})
 fig=plt.figure(figsize=(7,5.65));gs=fig.add_gridspec(2,4,left=.11,right=.98,bottom=.13,top=.85,hspace=.68,wspace=.95)
 axes=[fig.add_subplot(gs[0,:2]),fig.add_subplot(gs[0,2:]),fig.add_subplot(gs[1,1:3])]
 for ax,name,letter in zip(axes[:2],curves,'ab'):
  rr=refs[name];mask=(rr[:,0]>=s[0])&(rr[:,0]<=smax)
  ax.plot(s,curves[name],color=COLORS['secondary'],label='Recovered nose-region field')
  ax.plot(rr[mask,0],rr[mask,1],color=COLORS['primary'],ls='--',label='Li et al. (2008), digitized')
  ax.set_ylabel(r'$p_w/p_\infty$');ax.set_ylim(0,50);ax.set_yticks([0,10,20,30,40,50])
  ax.text(.5,-.37,'('+letter+') '+name.capitalize(),ha='center',transform=ax.transAxes)
 axes[2].plot(s,delta,color=COLORS['secondary']);axes[2].plot(common,ref_d,color=COLORS['primary'],ls='--')
 axes[2].set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$');axes[2].set_ylim(0,1.8);axes[2].set_yticks([0,.5,1,1.5])
 axes[2].text(.5,-.37,'(c) Windward minus leeward',ha='center',transform=axes[2].transAxes)
 for ax in axes:ax.set_xlim(0,1.5);ax.set_xticks([0,.5,1,1.5]);ax.set_xlabel(r'$s/r_n$');ax.grid(False)
 fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.54,.995),ncol=2,frameon=False)
 fig.text(.54,.90,r'Recovered domain: $s/r_n\leq1.4835$',ha='center',fontsize=9)
 apply(fig,1);exports={}
 for ext in ['pdf','svg','png']:
  p=O/('recovered_nose5_vs_Li2008.'+ext);fig.savefig(p,dpi=240,bbox_inches='tight',pad_inches=.06);exports[p.relative_to(R).as_posix()]=sha(p)
 plt.close(fig)
 report=dict(status='RECOVERED_NOSE_REGION_CANDIDATE_WITH_CLOSE_REFERENCE_COMPARISON',source_index=str(index),index_sha256=sha(index),source_files=source_files,
  physical_grid=[30,101,40],saved_extent=whole,wall_sphere_defect=sphere_defect,domain_s=[float(s[0]),smax],domain_end_tangent_angle_deg=end_theta,
  straight_cone_present=False,pressure_factor=scale,eos_rhoT_over_P_median=float(np.median(eos)),wall_temperature_ratio_range=[float(wall[1:,:,4].min()),float(wall[1:,:,4].max())],
  metrics=metrics,peaks=peaks,stored_dU_by_piece=updates,stored_dU_max=float(max(max(x.values()) for x in updates)),
  data_use='Suitable candidate for a restricted nose-region Figure9 comparison; no full downstream/straight-cone claim.',
  unresolved=['Exact production Config/source revision and full convergence history not recovered.','This is not a new acceptance test of the repaired dd59 solver.'],
  manuscript_modified=False,solver_executed=False,production_runs_launched=False,exports_sha256=exports,protected_manuscript_sha256=protected,visual_review_status='AWAITING_VISUAL_REVIEW')
 dump(C/'comparison_report.json',report)
 text=f'''# 新找回的圆头区结果

来源：E:\\code\\SF_3D\\singular_M6A1\\Result_00000240.pvts，4个VTS。已独立保存于source_field，原文件未改变。
物理网格30×101×40；额外保存一行极轴ghost和一层周向周期副本。壁面为单位球面，终点对应5°球锥连接位置；实际域只有0.02514≤s/r_n≤{smax:.8f}，没有直锥段。

重新从原始P读取两条相反经线（周向列0与20），压力乘50.4换算为p_w/p_inf。该比例与场内rho*T/P≈50.4一致，壁温比约3.72152。没有修改、滤波或移位原曲线。
在0.05≤s/r_n≤1.45的61个共同评价站位，背风、迎风曲线的范围归一化RMS差异分别约{metrics['leeward']['range_relative_RMS_percent']:.3f}%和{metrics['windward']['range_relative_RMS_percent']:.3f}%；这是读图曲线差异，不是实验不确定度或全域误差。
迎背压差峰值约{peaks['candidate_value']:.4f}，文献读图约{peaks['reference_value']:.4f}。保存的dU1至dU5物理内部最大值约{report['stored_dU_max']:.3g}；它们不是本轮重算的RHS，也不能代替修复后算子的收敛验收。

结论：这份数据是比先前示例更合适的圆头段比较候选，可以考虑用于图9的有限范围比较；不应拿它补画s/r_n>1.4835的下游。尚未找回准确原生产配置、源码提交和完整收敛历史，不声称审稿验证已全部完成。
本轮只搜索、读取、复制和后处理，没有启动求解器、MPI或长算，没有修改论文或图9。
'''
 (C/'README_核对结论.md').write_text(text,encoding='utf8')
 manifest={str(p.relative_to(C)):sha(p) for p in C.rglob('*') if p.is_file() and p.name!='FILES_SHA256.json'};dump(C/'FILES_SHA256.json',manifest)
 for p,expected in protected.items():assert sha(R/p)==expected
 print(json.dumps(dict(metrics=metrics,peaks=peaks,domain_end=smax,stored_dU_max=report['stored_dU_max'],preview=str(O/'recovered_nose5_vs_Li2008.png')),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
