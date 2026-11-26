"""Compare only independently accepted cylinder checkpoints, at common angles.

Figure contract: quantify remaining spatial differences in wall pressure, heat
flux and shock stand-off after iteration error has separately passed acceptance.
Three quantitative panels; Python/matplotlib; established Times New Roman,
distinguishable line styles, editable vector PDF/SVG and a PNG review preview.
No experimental uncertainty or grid-independence threshold is invented.
"""
from pathlib import Path
import sys,csv,json
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from run_cylinder_grid_convergence import D,O,read,dump,observe,cfg,sha,passed,np
NAMES=['A01_cylinder_G1','A02_cylinder_G2','A03_cylinder_G3']
def checkpoint_binary_identity(s):
 record=read(Path(s['checkpoint']).parent/'run_record.json')
 assert record['exit_code']==0 and record['action']=='solver' and record['native_steady_exit_marker_present']
 assert record['config_sha256']==sha(Path(s['checkpoint']).parent/'Config.cfg')
 if 'exe_sha256' in s:assert s['exe_sha256']==record['exe_sha256']
 probe=read(Path(s['acceptance_probe'])/'run_record.json');assert probe['exit_code']==0 and probe['action']=='probe'
 return record['exe_sha256'],probe['exe_sha256']
def relative_norm(a,b,t):
 e=a-b
 integ=np.trapezoid if hasattr(np,'trapezoid') else np.trapz
 return dict(L2=float(np.sqrt(integ(e*e,t)/max(integ(b*b,t),1e-300))),Linf=float(np.max(np.abs(e))/max(float(np.max(np.abs(b))),1e-300)),absolute_Linf=float(np.max(np.abs(e))))
def main():
 states=[];data=[];angles=[];configs=[]
 for name in NAMES:
  retained=name=='A02_cylinder_G2'
  if retained:
   provenance=read(R/'revision/retained_medium_paper_provenance.json');assert provenance['thermal_and_heatflux_source_verified']
   c=cfg(Path(provenance['source_config']));c.setdefault('aos_deg',0.)
   s=dict(status='retained_published_medium',accepted=False,checkpoint=provenance['field_source'],checkpoint_sha256=provenance['source_files'],exe_sha256=None,probe_sha256=None,acceptance_probe=None,extra_iteration_relative_drift=None,current_operator_convergence_verified=False)
  else:
   s=read(D/(name+'_progress.json'));assert s['status']=='accepted' and s['accepted'] and passed(s['final_metrics']),name
   assert max(s['extra_iteration_relative_drift'].values())<=1e-8
   s['exe_sha256'],s['probe_sha256']=checkpoint_binary_identity(s)
   c=cfg(Path(s['checkpoint']).parent/'Config.cfg')
  obs,files=observe(Path(s['checkpoint']),c)
  assert files==s['checkpoint_sha256'],'Checkpoint changed'
  if not retained and states:
   assert s['exe_sha256']==states[0]['exe_sha256']
   assert s['probe_sha256']==states[0]['probe_sha256']
  xy=obs['x'][:2].mean(axis=2);M=np.column_stack([2*xy[0],2*xy[1],np.ones(xy.shape[1])]);cx,cy,cc=np.linalg.lstsq(M,np.sum(xy*xy,axis=0),rcond=None)[0]
  radius=np.sqrt(cc+cx*cx+cy*cy);assert abs(radius-c['r_head'])<1e-10
  # The windward stagnation point is (cx-R,cy), not the first outlet row.
  # At zero incidence theta is signed wall angle from that upstream radius.
  assert abs(c['aoa_deg'])<1e-14 and abs(c['aos_deg'])<1e-14
  theta=np.unwrap(np.arctan2(xy[1]-cy,cx-xy[0]))
  assert np.all(np.diff(theta)>0)
  states.append(s);data.append(obs);angles.append(theta);configs.append(c)
 physical=['mach_ref','gamma','re_ref','te_ref','pr_ref','twall','r_head','lmodel','aoa_deg','aos_deg','theta_p_deg','geometry_type','sigma_y','yim','xim','lz_start','lz_end','select_scheme']
 for c in configs[1:]:assert all(c[k]==configs[0][k] for k in physical)
 assert [[int(c[k]) for k in ['nx','ny','nz']] for c in configs]==[[51,31,20],[101,61,20],[201,121,20]]
 assert max(abs(t[-1]-angles[0][-1]) for t in angles)<1e-10
 common=angles[-1];out=D/'comparison';out.mkdir(exist_ok=True)
 curves={key:[] for key in ['p','heat','h']};span_variation={};pinfty=1/(configs[0]['gamma']*configs[0]['mach_ref']**2)
 for name,d,t in zip(NAMES,data,angles):
  span_variation[name]={k:float(np.max(np.ptp(d[k],axis=1))/max(float(np.max(np.abs(d[k]))),1e-300)) for k in curves}
  for k in curves:curves[k].append(np.interp(common,t,d[k].mean(axis=1)))
 stats={k:{'coarse_minus_medium':relative_norm(v[0],v[1],common),'medium_minus_fine':relative_norm(v[1],v[2],common),'coarse_minus_fine':relative_norm(v[0],v[2],common)} for k,v in curves.items()}
 with (out/'common_angle_curves.csv').open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f);w.writerow(['wall_angle_deg']+[f'{k}_{g}' for k in curves for g in ['coarse','medium','fine']])
  w.writerows(zip(np.rad2deg(common),*[v for a in curves.values() for v in a]))
 with (out/'grid_differences.csv').open('w',newline='',encoding='utf8') as f:
  w=csv.writer(f);w.writerow(['quantity','pair','relative_L2_percent','relative_Linf_percent','absolute_Linf'])
  for k,v in stats.items():
   for pair,e in v.items():w.writerow([k,pair,100*e['L2'],100*e['Linf'],e['absolute_Linf']])
 extrema={name:{k:dict(stagnation=float(np.interp(0,t,d[k].mean(axis=1))),maximum=float(d[k].mean(axis=1).max()),minimum=float(d[k].mean(axis=1).min())) for k in curves} for name,d,t in zip(NAMES,data,angles)}
 iterative_to_grid={k:max(s['extra_iteration_relative_drift'][k]*max(1.,float(np.max(np.abs(d[k])))) for s,d in zip(states,data) if s['extra_iteration_relative_drift'] is not None)/max(stats[k]['medium_minus_fine']['absolute_Linf'],1e-300) for k in curves}
 report=dict(status='coarse_fine_converged_retained_medium_compared',claim='Resolution comparison with the existing published medium field; not a new certificate of same-operator three-grid convergence.',grids=[[51,31,20],[101,61,20],[201,121,20]],refined_directions='wall and wall normal, interval ratio 2; homogeneous span fixed at 20',wall_angle_definition='Signed angle from upstream stagnation radius; zero incidence; includes both sides and both outlet endpoints',common_wall_angles_degrees=[float(np.rad2deg(common[0])),float(np.rad2deg(common[-1]))],common_stations=len(common),comparison_interpolation='piecewise linear onto fine-grid wall angles; no extrapolation',heat_flux='nondimensional conductive heat into wall, five nearest normal nodes, fourth-degree polynomial derivative, Sutherland viscosity at common wall T; same formula on every grid',normalization='pressure p_inf is common; heat flux uses one common fine stagnation value for plotting; norms use unnormalized physical quantities',relative_differences=stats,quantities=extrema,span_relative_range=span_variation,extra_iteration_Linf_change_to_medium_fine_grid_difference=iterative_to_grid,iteration_error_below_one_percent_of_grid_difference=all(v<.01 for v in iterative_to_grid.values()),GCI_claimed=False,medium_recomputed=False,medium_current_operator_steady_verified=False,checkpoint_sources=[dict(case=n,checkpoint=s['checkpoint'],checkpoint_sha256=s['checkpoint_sha256'],exe_sha256=s['exe_sha256'],acceptance_probe=s['acceptance_probe'],status=s['status']) for n,s in zip(NAMES,states)])
 dump(out/'comparison.json',report)
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 matplotlib.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'stix','font.size':10,'axes.labelsize':11,'legend.fontsize':9,'axes.linewidth':.8,'lines.linewidth':1.25,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'pdf.fonttype':42,'svg.fonttype':'none'})
 fig,axs=plt.subplots(1,3,figsize=(7.2,2.65),layout='constrained');labels=['Coarse (51 × 31 × 20)','Medium (published, 101 × 61 × 20)','Fine (201 × 121 × 20)'];colors=['#222222','#2166ac','#d73027'];styles=[':', '--','-']
 heat_scale=float(np.interp(0,common,curves['heat'][2]));assert abs(heat_scale)>1e-15
 for ax,k,ylabel,scale in zip(axs,curves,[r'$p_w/p_\infty$',r'$q_w/q_{w,0}^{\mathrm{fine}}$',r'$H/R$'],[pinfty,heat_scale,configs[0]['r_head']]):
  for v,label,color,style in zip(curves[k],labels,colors,styles):ax.plot(np.rad2deg(common),v/scale,label=label,color=color,linestyle=style)
  ax.set_xlabel(r'$\theta$ (deg)');ax.set_ylabel(ylabel);ax.set_xlim(np.rad2deg(common[0]),np.rad2deg(common[-1]));ax.grid(color='.9',linewidth=.4)
 for i,ax in enumerate(axs):ax.text(.5,-.34,f'({chr(97+i)})',transform=ax.transAxes,ha='center')
 axs[0].legend(loc='best',frameon=False)
 for ext in ['pdf','svg','png']:fig.savefig(out/f'cylinder_three_grid_comparison.{ext}',dpi=300,bbox_inches='tight')
 plt.close(fig)
 notes=['# 圆柱三网格收敛比较','', '粗、细两套经独立方程残差、边界投影、激波速度/加速度和额外迭代漂移验收；中网格保留已核实的原稿温度/热流来源，不额外迭代。中网格原生产源版本及当前算子稳态相容性未据此重新认证。', '', '仅壁面与法向同时二倍加密，均匀展向20点不变；不能将本图称为完整三维网格收敛。','', '中—细网格相对差异：']
 for k in curves:notes.append(f'- {k}: L2={100*stats[k]["medium_minus_fine"]["L2"]:.6g}%，L∞={100*stats[k]["medium_minus_fine"]["Linf"]:.6g}%。')
 notes+=['',f'额外迭代误差是否均小于中细网格差异的1%：{report["iteration_error_below_one_percent_of_grid_difference"]}。','未自动指定“网格无关”的任意百分比阈值，未据三点曲线直接声称渐近阶数或GCI。']
 (out/'比较说明.md').write_text('\n'.join(notes),encoding='utf8');print(json.dumps(report,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
