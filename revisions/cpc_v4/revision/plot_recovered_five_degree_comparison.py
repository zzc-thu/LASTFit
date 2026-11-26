"""Compare the recovered 5-degree field with Li Figure 3, without running CFD."""
from pathlib import Path
import sys,re,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path[:0]=['F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages',str(R/'revision')]
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pointwise_plot_style import apply,COLORS

D=R/'results/five_degree_comparison_preview';D.mkdir(exist_ok=True)
O=R/'figures_new/five_degree_comparison_preview';O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,value):p.write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf8')
def stats(p,ref):
 e=p-ref
 return dict(N=len(e),MAE=float(np.mean(abs(e))),RMS=float(np.sqrt(np.mean(e*e))),
             range_relative_RMS_percent=float(100*np.sqrt(np.mean(e*e))/np.ptp(ref)),max_abs_difference=float(max(abs(e))))

def main():
 protected=[R/'cpc_new_CPCstyle_CPC_v4.tex',R/'output/pdf/manuscript_v4_original_cone_restored.pdf',
  R/'results/five_degree_cone_search/five_degree_wall_pressure_candidate.npz',
  R/'results/cone_reference_correspondence/Li2008_leeward_fullrange.csv',
  R/'results/cone_reference_correspondence/Li2008_windward_fullrange.csv']
 before={p.relative_to(R).as_posix():sha(p) for p in protected}
 audit=json.loads((R/'results/five_degree_cone_search/five_degree_field_audit.json').read_text(encoding='utf8'))
 base=R/'code/LASTFit_dd59ee8e59a3_baseline/example/blunt_cone_aoa1'
 assert sha(base/'output/Result_00000002.pvts')==audit['source_index_sha256']
 for v in audit['source_files']:assert sha(base/'output'/v['name'])==v['sha256'],v['name']
 cfg=(base/'Config.cfg').read_text(encoding='utf8')
 active='\n'.join(x.split('!')[0] for x in cfg.splitlines())
 def value(name):return float(re.search(r'^\s*'+name+r'\s*=\s*([0-9.dDeE+-]+)',active,re.M|re.I)[1].replace('d','e').replace('D','E'))
 gamma=value('Gamma');mach=value('Mach_Ref');theta=value('theta_p_deg')
 assert mach==6 and gamma==1.4 and theta==5 and value('AoA_Deg')==1
 pressure_factor=gamma*mach*mach
 archive=np.load(R/'results/five_degree_cone_search/five_degree_wall_pressure_candidate.npz')
 wall=archive['wall'];data={}
 for name,k in [('leeward',0),('windward',20)]:
  native=archive[name];x=wall[1:,k,0];angle=np.deg2rad(theta);xt=1-np.sin(angle);st=np.pi/2-angle
  expected_s=np.where(x<=xt,np.arccos(np.clip(1-x,-1,1)),st+(x-xt)/np.cos(angle))
  np.testing.assert_allclose(native[:,0],expected_s,atol=1e-14,rtol=0)
  np.testing.assert_allclose(native[:,1],pressure_factor*wall[1:,k,3],atol=1e-13,rtol=0)
  reference=np.loadtxt(R/'results/cone_reference_correspondence'/('Li2008_'+name+'_fullrange.csv'),delimiter=',',skiprows=1)
  assert np.all(np.diff(native[:,0])>0) and np.all(np.diff(reference[:,0])>0)
  data[name]=dict(native=native,reference=reference[:,:2])
  with (D/(name+'_source_data.csv')).open('w',encoding='utf8',newline='') as f:
   w=csv.writer(f);w.writerow(['source','s_over_rn','pw_over_pinf'])
   w.writerows(('recovered_5deg',*v) for v in native)
   w.writerows(('Li2008_Fig3_solid_digitized',*v) for v in reference[:,:2])
 s=data['leeward']['native'][:,0]
 assert np.array_equal(s,data['windward']['native'][:,0])
 native_delta=data['windward']['native'][:,1]-data['leeward']['native'][:,1]
 lo=max(v['reference'][0,0] for v in data.values());hi=min(v['reference'][-1,0] for v in data.values())
 common=np.linspace(lo,hi,500)
 ref_delta=np.interp(common,*data['windward']['reference'].T)-np.interp(common,*data['leeward']['reference'].T)
 evaluation=np.arange(.05,3.051,.05)
 assert evaluation[0]>=lo and evaluation[-1]<=hi
 metrics={};values={}
 for name,d in data.items():
  p=np.interp(evaluation,*d['native'].T);ref=np.interp(evaluation,*d['reference'].T)
  metrics[name]=stats(p,ref);values[name+'_candidate']=p;values[name+'_reference']=ref
 dp=values['windward_candidate']-values['leeward_candidate'];dr=values['windward_reference']-values['leeward_reference']
 metrics['wind_minus_lee']=stats(dp,dr)
 peaks={}
 for name,xx,yy in [('candidate_difference',s,native_delta),('reference_difference',common,ref_delta)]:
  k=int(np.argmax(yy));peaks[name]=dict(value=float(yy[k]),s_over_rn=float(xx[k]))
 peaks['peak_difference_ratio']=peaks['candidate_difference']['value']/peaks['reference_difference']['value']
 first_common=max(lo,s[0])
 nose={name:dict(s_over_rn=float(first_common),candidate=float(np.interp(first_common,*d['native'].T)),reference=float(np.interp(first_common,*d['reference'].T))) for name,d in data.items()}
 for v in nose.values():v['relative_difference_percent']=100*(v['candidate']/v['reference']-1)
 contract=dict(backend='Python matplotlib',archetype='quantitative grid',
  question='Can the recovered same-geometry five-degree snapshot support the Figure 9 pressure validation?',
  evidence={'a':'Leeward native pressure versus independently digitized Li Figure 3 left solid line.',
            'b':'Windward native pressure versus independently digitized Li Figure 3 right solid line.',
            'c':'Windward-minus-leeward at common positions for each source separately.'},
  geometry='Both 5 degrees; AoA 1 degree; Mach 6 configuration.',
  plotting='Original 120 native meridian nodes; straight-line joins only; no smoothing, shifting or pressure refitting.',
  reference='Previously source-registered solid-line digitization, no new fitting to the recovered solution.',
  export=['PDF with embedded text','SVG with editable text','PNG'],font='Times New Roman',
  risks=['Snapshot lacks a complete convergence record.','Digitization precision is not experimental uncertainty.'],
  preview_only=True)
 dump(D/'figure_contract.json',contract)
 mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman',
  'mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','svg.fonttype':'none','pdf.fonttype':42})
 fig=plt.figure(figsize=(7.0,5.65))
 gs=fig.add_gridspec(2,4,left=.11,right=.98,bottom=.13,top=.865,hspace=.68,wspace=.95)
 axes=[fig.add_subplot(gs[0,:2]),fig.add_subplot(gs[0,2:]),fig.add_subplot(gs[1,1:3])]
 for ax,name,letter in zip(axes[:2],['leeward','windward'],'ab'):
  d=data[name]
  ax.plot(*d['native'].T,color=COLORS['secondary'],label=r'Recovered $5^\circ$ field')
  ax.plot(*d['reference'].T,color=COLORS['primary'],ls='--',label='Li et al. (2008), digitized')
  ax.set_ylabel(r'$p_w/p_\infty$');ax.set_ylim(0,60);ax.set_yticks(np.arange(0,61,10))
  ax.text(.5,-.37,'('+letter+') '+name.capitalize(),ha='center',transform=ax.transAxes)
 axes[2].plot(s,native_delta,color=COLORS['secondary'])
 axes[2].plot(common,ref_delta,color=COLORS['primary'],ls='--')
 axes[2].set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$')
 axes[2].set_ylim(0,max(1.8,float(native_delta.max())*1.12));axes[2].set_yticks([0,.5,1,1.5])
 axes[2].text(.5,-.37,'(c) Windward minus leeward',ha='center',transform=axes[2].transAxes)
 for ax in axes:
  ax.set_xlim(0,3.6);ax.set_xticks([0,1,2,3]);ax.set_xlabel(r'$s/r_n$');ax.grid(False)
 fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.54,.992),ncol=2,frameon=False)
 style=apply(fig,1)
 exports={}
 for ext in ['pdf','svg','png']:
  path=O/('five_degree_vs_Li2008.'+ext);fig.savefig(path,dpi=240,bbox_inches='tight',pad_inches=.06);exports[path.relative_to(R).as_posix()]=sha(path)
 plt.close(fig)
 # Retain the exact plotted arrays and common-grid numbers for review.
 np.savez_compressed(D/'plot_data.npz',candidate_s=s,candidate_difference=native_delta,reference_s=common,reference_difference=ref_delta,
   evaluation_s=evaluation,**values,**{name+'_'+key+'_curve':value for name,d in data.items() for key,value in d.items()})
 with (D/'common_grid_comparison.csv').open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f);w.writerow(['s_over_rn','candidate_leeward','reference_leeward','candidate_windward','reference_windward','candidate_wind_minus_lee','reference_wind_minus_lee'])
  w.writerows(zip(evaluation,values['leeward_candidate'],values['leeward_reference'],values['windward_candidate'],values['windward_reference'],dp,dr))
 report=dict(status='PLOTTED_FOR_REVIEW_NOT_REPLACED_IN_PAPER',code_baseline=audit['baseline'],source_field=audit['source'],
  geometry_deg=5,pressure_normalization=pressure_factor,wall_columns_zero_based=dict(leeward=0,windward=20),native_points=120,
  comparison_grid=dict(N=61,range=[.05,3.05],purpose='Same 61 evaluation stations as previous Figure 9; interpolated values, not independent measurements.'),
  metrics=metrics,nose_at_same_readable_station=nose,pressure_difference_peaks=peaks,style=style,exports_sha256=exports,
  protected_inputs_sha256=before,field_sources_verified=True,reference_source='Li Figure 3 solid lines, left leeward/right windward',
  uncertainty_note='Source reading precision is not experimental uncertainty; no confidence intervals or experimental error claimed.',
  assessment='NOT_SUITABLE_AS_CURRENT_FIGURE9_VALIDATION_RESULT: visible pressure and asymmetry mismatches plus missing steady convergence record. The discrepancy alone does not establish its cause.',
  manuscript_modified=False,pdf_replaced=False,solver_executed=False,production_runs_launched=False,visual_review_status='AWAITING_VISUAL_REVIEW')
 for path,expected in before.items():assert sha(R/path)==expected,path
 dump(D/'comparison_report.json',report)
 note=f'''# 找回的5°结果与Li文献：叠图后的判断

红实线为找回的5°场，蓝虚线为Li等(2008)图3实线的独立读图结果。左图背风、右图迎风，下图是迎风减背风。长度统一s/r_n，压力统一p_w/p_inf；保留全部120个物理壁面站位，没有平滑、平移或调幅。

## 叠图读数

在同一可辨近鼻部站位s/r_n={first_common:.5f}，背风压力为{nose['leeward']['candidate']:.3f}，文献为{nose['leeward']['reference']:.3f}，相差约{nose['leeward']['relative_difference_percent']:.1f}%；迎风压力为{nose['windward']['candidate']:.3f}，文献为{nose['windward']['reference']:.3f}。
迎风减背风的峰值：找回场{peaks['candidate_difference']['value']:.4f}（s/r_n={peaks['candidate_difference']['s_over_rn']:.4f}），文献约{peaks['reference_difference']['value']:.4f}（s/r_n={peaks['reference_difference']['s_over_rn']:.4f}）。
在与上一轮一致的61个共同评价站位(0.05至3.05)，两条壁压的范围归一化RMS差异分别为{metrics['leeward']['range_relative_RMS_percent']:.2f}%和{metrics['windward']['range_relative_RMS_percent']:.2f}%。这些是读图曲线差异，不是独立实验误差或已接受的求解器精度。

## 能否用于图9

目前不适合直接替换为图9中的验证结果：同为5°几何，绝对壁压及迎背面不对称仍有明显偏差，且缺少与这份快照匹配的完整稳态收敛依据。
这张图可用于诊断候选场，不能据它宣称与文献吻合。偏差并不能单独确定原因；后续应先核对实际流动状态、归一化与完整收敛记录，不能仅靠重画或调整曲线解决。
本轮只读场文件并后处理；未改论文、未替换PDF、未启动求解器或长算。
'''
 (D/'比较判断_中文.md').write_text(note,encoding='utf8')
 print(json.dumps(dict(metrics=metrics,nose=nose,peaks=peaks,preview=str(O/'five_degree_vs_Li2008.png'),manuscript_unchanged=True,solver_executed=False),ensure_ascii=False),flush=True)

if __name__=='__main__':main()
