"""Preview the other recovered 100x151x40 cone field and its late-snapshot drift."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path[:0]=['F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages',str(R/'revision')]
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pointwise_plot_style import apply,COLORS
D=R/'results/five_degree_deep_search/legacy_5deg_100x151x40'
O=R/'figures_new/five_degree_deep_search';O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')

def main():
 data=np.load(D/'plot_data.npz');analysis=json.loads((D/'analysis.json').read_text(encoding='utf8'))
 files=[R/'cpc_new_CPCstyle_CPC_v4.tex',R/'output/pdf/manuscript_v4_original_cone_restored.pdf',D/'analysis.json',D/'plot_data.npz']
 files += [D/f'snapshot_{n:02}_{side}.csv' for n in [15,16,17] for side in ['leeward','windward']]
 frozen={p.relative_to(R).as_posix():sha(p) for p in files}
 record=next(x for x in analysis['snapshots'] if x['snapshot']==17)
 assert sha(Path(record['index']))==record['index_sha256']
 for p in record['source_files']:assert sha(Path(p['path']))==p['sha256']
 assert analysis['configuration']['theta_p_deg']==5 and analysis['configuration']['mach_ref']==6
 sets={n:{side:np.loadtxt(D/f'snapshot_{n:02}_{side}.csv',delimiter=',',skiprows=1) for side in ['leeward','windward']} for n in [15,16,17]}
 refs={side:data['reference_'+side] for side in ['leeward','windward']}
 for side in refs:np.testing.assert_array_equal(sets[17][side],data[side])
 contract=dict(backend='Python matplotlib',archetype='quantitative grid',
  purpose='Compare the second recovered five-degree field with Li and expose its recorded late-snapshot changes.',
  panels=['leeward wall pressure','windward wall pressure','windward minus leeward'],
  primary_window=[0,3.6],full_field_max_s=float(data['native_s'][-1]),
  processing='Original 100 wall nodes retained; linear joins only; no smoothing, rescaling to match the reference or downstream reference extrapolation.',
  reference='Li2008 Figure3 solid-line digitization, left leeward/right windward.',
  secondary='Snapshots15/16/17 on the full recovered streamwise domain; index numbers are not asserted as certified iteration counts.',
  font='Times New Roman',palette='Shared red present/blue dashed reference; grey historical snapshots',
  exports=['PDF','SVG editable text','PNG'],preview_only=True)
 dump(D/'figure_contract.json',contract)
 mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','svg.fonttype':'none','pdf.fonttype':42})
 exports={}
 def draw(name,show_history):
  fig=plt.figure(figsize=(7.0,5.65));gs=fig.add_gridspec(2,4,left=.11,right=.98,bottom=.13,top=.85,hspace=.68,wspace=.95)
  axes=[fig.add_subplot(gs[0,:2]),fig.add_subplot(gs[0,2:]),fig.add_subplot(gs[1,1:3])]
  styles=[(15,'#a5a5a5',':','Snapshot 15'),(16,'#555555','-.','Snapshot 16'),(17,COLORS['secondary'],'-','Snapshot 17')]
  if not show_history:styles=styles[-1:]
  for ax,side,letter in zip(axes[:2],['leeward','windward'],'ab'):
   for number,color,ls,label in styles:
    a=sets[number][side];ax.plot(*a.T,c=color,ls=ls,label=label if show_history else 'Recovered full-cone field')
   ax.plot(*refs[side].T,c=COLORS['primary'],ls='--',label='Li et al. (2008), digitized')
   ax.set_ylim(0,50);ax.set_yticks([0,10,20,30,40,50]);ax.set_ylabel(r'$p_w/p_\infty$')
   ax.text(.5,-.37,'('+letter+') '+side.capitalize(),ha='center',transform=ax.transAxes)
  all_delta=[]
  for number,color,ls,label in styles:
   s=sets[number]['leeward'][:,0];assert np.array_equal(s,sets[number]['windward'][:,0])
   delta=sets[number]['windward'][:,1]-sets[number]['leeward'][:,1];all_delta.append(delta)
   axes[2].plot(s,delta,c=color,ls=ls)
  axes[2].plot(data['reference_s'],data['reference_difference'],c=COLORS['primary'],ls='--')
  minimum=min(float(x.min()) for x in all_delta);maximum=max(float(x.max()) for x in all_delta)
  axes[2].set_ylim(min(0,minimum*1.1),max(1.8,maximum*1.1));axes[2].set_yticks([0,.5,1,1.5])
  axes[2].set_ylabel(r'$(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$')
  axes[2].text(.5,-.37,'(c) Windward minus leeward',ha='center',transform=axes[2].transAxes)
  end=float(data['native_s'][-1]);limit=np.ceil(end*10)/10 if show_history else 3.6
  for ax in axes:
   ax.set_xlim(0,limit);ax.set_xticks(np.arange(0,limit+.01,1));ax.set_xlabel(r'$s/r_n$');ax.grid(False)
  fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.54,.998),ncol=2,frameon=False)
  note=r'Grid: $100\times151\times40$' if not show_history else 'Full recovered domain; reference curve ends at its published range'
  fig.text(.54,.90 if not show_history else .875,note,ha='center',fontsize=9)
  apply(fig,1)
  for ext in ['pdf','svg','png']:
   p=O/(name+'.'+ext);fig.savefig(p,dpi=240,bbox_inches='tight',pad_inches=.06);exports[p.relative_to(R).as_posix()]=sha(p)
  plt.close(fig)
 draw('legacy_full5_100x151x40_vs_Li2008',False)
 draw('legacy_full5_late_snapshots_15_16_17',True)
 report=dict(preview_only=True,source_snapshot=17,source_directory=analysis['source_directory'],
  grid=[100,151,40],comparison_window=[0,3.6],native_domain_max_s=float(data['native_s'][-1]),
  metrics=analysis['metrics'],pressure_difference_peaks=analysis['peaks'],late_snapshot_drift=analysis['wall_pressure_drift'],
  interpretation='Matched five-degree geometry, but pressure curves differ and late snapshots still change; this is a preview, not a claim of converged validation.',
  exports_sha256=exports,protected_sha256=frozen,manuscript_replaced=False,solver_executed=False,production_runs_launched=False,visual_review_status='AWAITING_VISUAL_REVIEW')
 dump(D/'plot_preview_report.json',report)
 m=analysis['metrics'];p=analysis['peaks'];drift=analysis['wall_pressure_drift']['16_to_17']
 note=f'''# 另一份全长5°结果的预览

网格100×151×40，主预览使用保存的第17号快照；只显示与文献有共同数据的0≤s/r_n≤3.6窗口。原场实际延伸至s/r_n={data['native_s'][-1]:.5f}，全域及15、16、17号快照对比另图完整保留；没有外推文献。
三面板分别为背风壁压、迎风壁压及迎风减背风，使用原始物理壁面点，不平滑、不平移。

在先前统一的61站位(0.05至3.05)，两面壁压的范围归一化RMS差异分别为{m['leeward']['range_relative_RMS_percent']:.2f}%、{m['windward']['range_relative_RMS_percent']:.2f}%。压差峰值为{p['candidate']['value']:.4f}，文献读图约{p['reference']['value']:.4f}。
第16→17号快照的背风、迎风壁压最大变化仍约{drift['leeward']['max_pressure_change_reference_window']:.3f}、{drift['windward']['max_pressure_change_reference_window']:.3f}(p/p_inf)，约占峰值壁压2%。这与完整收敛验证不同，暂不把本图作为终稿中的稳态验证结论。
两面差异指标来自读图曲线比较，不是实验误差或统计置信区间。

本轮只后处理已有结果，未替换论文，未运行求解器或长算。图中快照编号不等于已核实的绝对迭代步数。
'''
 (D/'另一份全长结果预览说明.md').write_text(note,encoding='utf8')
 for name,expected in frozen.items():assert sha(R/name)==expected,name
 print(json.dumps(dict(preview='figures_new/five_degree_deep_search/legacy_full5_100x151x40_vs_Li2008.png',full_domain_history='figures_new/five_degree_deep_search/legacy_full5_late_snapshots_15_16_17.png',metrics=m,peaks=p,source_data_unchanged=True),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
