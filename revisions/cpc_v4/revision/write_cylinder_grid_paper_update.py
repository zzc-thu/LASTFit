"""After real acceptance, insert measured resolution results and redline replies.

Preserves the existing manuscript medium field as explicitly requested. This
does not recertify that archived field under the repaired operator or claim a
formal global convergence order. PDFs are built as drafts pending visual QA.
"""
from pathlib import Path
import json,sys,hashlib,shutil,subprocess,re,difflib,datetime,zipfile
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from run_cylinder_grid_convergence import D,read,passed,sha
from prepare_approved_figure_manuscript import marked_words,revision_html
from prepare_gcl_manuscript import clean
from build_approved_figure_responses import PREAMBLE,esc
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def build(source,job,folder,passes=3):
 folder.mkdir(parents=True,exist_ok=True);before=sha(source)
 for n in range(passes):
  with (folder/f'{job}_pass{n+1}.txt').open('w',encoding='utf8') as log:
   p=subprocess.run(['F:/texlive/2023/bin/windows/xelatex.exe','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(folder),'-jobname='+job,str(source)],cwd=R,stdout=log,stderr=subprocess.STDOUT)
  assert p.returncode==0,f'Compilation failed: {job}; inspect preserved log'
  assert sha(source)==before,'Source changed during compilation'
 return folder/(job+'.pdf')
def chinese_edits(old,new):
 parts=[]
 for tag,i,j,k,l in difflib.SequenceMatcher(None,old,new,autojunk=False).get_opcodes():
  if tag=='equal':parts.append(esc(new[k:l]))
  elif tag in ['insert','replace']:parts.append(r'\done{'+esc(new[k:l])+r'}')
 return ''.join(parts)
def main():
 for name in ['A01_cylinder_G1','A03_cylinder_G3']:
  s=read(D/(name+'_progress.json'));assert s.get('accepted') and passed(s['final_metrics'])
 report=read(D/'comparison/comparison.json');assert report['status']=='coarse_fine_converged_retained_medium_compared'
 maintex=R/'cpc_new_CPCstyle_CPC_v4.tex';before=maintex.read_text(encoding='utf8')
 assert r'\label{app:cylinder-resolution}' not in before,'Already inserted; inspect the existing revision instead of duplicating'
 stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S');out=R/'output'/('Revision_Cylinder_Grid_'+stamp);out.mkdir()
 history=R/'revision/history'/('pre_cylinder_grid_'+stamp);history.mkdir()
 response=read(R/'revision/responses_nose_domain_cn.json');old_response={v['ID']:dict(v) for v in response['records']}
 for rel in ['cpc_new_CPCstyle_CPC_v4.tex','revision/responses_nose_domain_cn.json','revision/reviewer_progress.json','revision/current_delivery.json','revision/逐字修订对照.html']:
  p=R/rel;q=history/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
 figdir=R/'figures_new/cylinder_grid_convergence_20261127';figdir.mkdir(exist_ok=True)
 for p in (D/'comparison').glob('cylinder_three_grid_comparison.*'):shutil.copy2(p,figdir/p.name)
 stats=report['relative_differences'];quant=report['quantities'];red=lambda s:marked_words('',s)
 text=r'\clearpage'+'\n'+r'\section{'+red('Cylinder flow: comparison of spatial resolutions')+'}\n'+r'\label{app:cylinder-resolution}'+'\n\n'
 text+=red(r'The coarse and fine cylinder cases use $51\times31\times20$ and $201\times121\times20$ physical nodes. Their initial fields originate from the existing $101\times61\times20$ medium-grid field; native repartitioning preserves physical values exactly. Only the coarse and fine cases are newly integrated. The medium-grid field is the archived field used for the thermal comparison in the original manuscript and is retained without additional time integration. Surface and wall-normal interval counts are doubled successively, while the homogeneous span retains 20 points. The comparison is made at common physical wall angles, with zero angle at the upstream stagnation point.')+'\n\n'
 text+=red(r'The newly integrated cases satisfy a maximum component-scaled independent-equation residual of $10^{-9}$, a boundary-projection change of $10^{-11}$, and shock-velocity and shock-acceleration limits of $10^{-10}$. Additional iterations check wall-pressure, conductive-heat-flux and shock-height changes. Algebraic flow rows are excluded consistently from the implicit residual and Jacobian action. Five nearest wall-normal nodes define the same local polynomial temperature derivative on every grid. Pressure is normalized by the common free-stream pressure, and every heat-flux curve is normalized by the fine-grid stagnation value; individual curve peaks are not used.')+'\n\n'
 text+=r'\begin{figure}[htbp]\centering'+'\n'+r'\includegraphics[width=0.98\textwidth]{figures_new/cylinder_grid_convergence_20261127/cylinder_three_grid_comparison.pdf}'+'\n'+r'\caption{'+red('Cylinder resolution comparison: wall pressure, conductive heat flux and fitted-shock height. The medium field from the original manuscript is retained; the coarse and fine fields are newly converged.')+'}\n'+r'\label{fig:cylinder-three-grid}'+'\n'+r'\end{figure}'+'\n\n'
 text+=r'\begin{table}[htbp]\centering\small'+'\n'+r'\caption{'+red('Relative differences at common wall angles, in percent. Norms use the unnormalized quantities; no extrapolation beyond the shared wall domain is applied.')+'}\n'+r'\label{tab:cylinder-grid-differences}'+'\n'+r'\begin{tabular}{lrrr}\toprule'+'\n'+r'\rev{Quantity} & \rev{Coarse--medium $L_2$} & \rev{Medium--fine $L_2$} & \rev{Medium--fine $L_\infty$} \\ \midrule'+'\n'
 for key,label in [('p',r'$p_w$'),('heat',r'$q_w$'),('h',r'$H$')]:
  v=stats[key];vals=[100*v['coarse_minus_medium']['L2'],100*v['medium_minus_fine']['L2'],100*v['medium_minus_fine']['Linf']]
  text+=r'\rev{'+label+'} & '+' & '.join(r'\rev{'+f'{x:.6g}'+'}' for x in vals)+r' \\'+'\n'
 text+=r'\bottomrule\end{tabular}\end{table}'+'\n\n'
 text+=red(r'The new coarse and fine runs use the repaired operator and the recorded convergence checks. The original production build and repaired-operator steady consistency of the retained medium field have not been re-established here. Accordingly, this comparison quantifies resolution sensitivity of the available fields and is not used to infer a formal global order or a Grid Convergence Index.')+'\n\n'
 new=before.replace(r'\begin{thebibliography}{00}',text+r'\begin{thebibliography}{00}',1);assert new!=before
 maintex.write_text(new,encoding='utf8')
 (out/'cylinder_resolution_insert.tex').write_text(text,encoding='utf8')
 pdf=build(maintex,'manuscript_v4_cylinder_grid',out/'build')
 aux=(out/'build/manuscript_v4_cylinder_grid.aux').read_text(encoding='utf8',errors='replace')
 labels={k:dict(number=n,page=p) for k,n,p in re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{([^}]+)\}',aux)}
 v=next(x for x in response['records'] if x['ID']=='R1.2')
 values='；'.join(f'{label}中细网格L2差异为{100*stats[key]["medium_minus_fine"]["L2"]:.6g}%' for key,label in [('p','壁压'),('heat','热流'),('h','激波高度')])
 v.update(state='partial',state_cn='部分完成',title='已补粗细收敛结果与原中网格的分辨率比较',reply_cn='我们已补充圆柱粗、中、细三种分辨率的实际结果对比。粗、细网格由现有中网格场插值作为初场，分别通过独立方程残差、代数边界约束、激波量及额外迭代漂移验收；原稿中网格场保持不变，没有重新时间推进。'+values+'。新表和新图统一使用物理壁面角度及相同后处理方法，未逐条按自身峰值归一化。正文明确原中网格生产构建和修复算子稳态相容性没有在此重新认证，因此本项补充报告分辨率敏感性，不声称已获得同一修复算子的完整三网格精度阶或GCI。',location=f'附录{labels["app:cylinder-resolution"]["number"]}；图{labels["fig:cylinder-three-grid"]["number"]}（第{labels["fig:cylinder-three-grid"]["page"]}页）；表{labels["tab:cylinder-grid-differences"]["number"]}。',completed=['粗、细网格真实收敛与额外迭代检查','原中网格温度/热流来源核实并保留','统一物理坐标的壁压、热流、激波高度比较'],remaining=['原中网格原生产构建及修复算子稳态相容性未据此重新认证；未声明形式精度阶。'],evidence='results/cylinder_grid_convergence_20261126/comparison/comparison.json')
 quotes={x['ID']:x['original'] for x in response['records']};qsha=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest();assert qsha==response['original_quotes_sha256']
 response.update(review_counts={k:sum(x['state']==k for x in response['records']) for k in ['complete','partial','long_compute_hold']},manuscript_pdf=pdf.relative_to(R).as_posix(),manuscript_tex_sha256=sha(maintex),figure_locations=labels,production_runs_launched=True,readiness='draft_pending_visual_review')
 dump(R/'revision/responses_nose_domain_cn.json',response)
 for mode in ['all','completed']:
  records=response['records'] if mode=='all' else [x for x in response['records'] if x['state']=='complete']
  lines=[PREAMBLE,r'\begin{center}\Large\bfseries 审稿意见逐条回复（中文修订稿）\end{center}'];md=['# 审稿意见逐条回复（中文修订稿）','']
  for item in records:
   title=item['ID']+'：'+item['title'];reply=chinese_edits(old_response[item['ID']]['reply_cn'],item['reply_cn']) if item['ID']=='R1.2' else r'\done{'+esc(item['reply_cn'])+'}'
   lines += [r'\Needspace{7\baselineskip}',r'\subsection*{'+esc(title)+'}',esc('状态：'+item['state_cn'])+r'\par',r'\begin{quote}\small '+esc(' '.join(item['original'].split()))+r'\end{quote}',r'\textbf{回复：}'+reply+r'\par',esc('修改位置：'+item['location'])+r'\par']
   if item['remaining']:lines.append(esc('待补：'+'；'.join(item['remaining']))+r'\par')
   md += ['## '+title,'','状态：'+item['state_cn'],'','\n'.join('> '+z for z in item['original'].splitlines()),'','回复：'+item['reply_cn'],'','修改位置：'+item['location'],'']
  lines.append(r'\end{document}');job='responses_cylinder_grid_cn' if mode=='all' else 'completed_responses_cn';source=R/'revision'/(job+'.tex');source.write_text('\n'.join(lines),encoding='utf8')
  if mode=='all':(R/'revision/审稿意见逐条回复_中文修订稿.md').write_text('\n'.join(md),encoding='utf8')
  build(source,job,out/'build',2)
 progress=read(R/'revision/reviewer_progress.json');entry=next(x for x in progress['entries'] if x['ID']=='R1.2')
 for key in ['state','completed','remaining','evidence']:entry[key]=v[key]
 progress['counts']=response['review_counts'];dump(R/'revision/reviewer_progress.json',progress)
 (R/'revision/逐字修订对照.html').write_text(revision_html((R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf8'),clean(new)),encoding='utf8')
 import fitz
 with fitz.open(pdf) as document:
  pages=len(document);qa=out/'page_previews';qa.mkdir()
  for i in range(max(0,int(labels['app:cylinder-resolution']['page'])-1),min(pages,int(labels['app:cylinder-resolution']['page'])+3)):
   document[i].get_pixmap(matrix=fitz.Matrix(1.3,1.3)).save(qa/f'page_{i+1:02d}.png')
 images=sorted(set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',new)))
 with zipfile.ZipFile(out/'LASTFit_Cylinder_Grid_LaTeX_Source.zip','w',zipfile.ZIP_DEFLATED) as z:
  for rel in ['cpc_new_CPCstyle_CPC_v4.tex','revision/responses_cylinder_grid_cn.tex','revision/completed_responses_cn.tex',*images]:z.write(R/rel,rel)
  for p in (D/'comparison').iterdir():
   if p.is_file():z.write(p,p.relative_to(R).as_posix())
 delivery=dict(date=datetime.datetime.now().date().isoformat(),folder=out.relative_to(R).as_posix(),manuscript=pdf.relative_to(R).as_posix(),manuscript_tex='cpc_new_CPCstyle_CPC_v4.tex',tex_sha256=sha(maintex),pdf_sha256=sha(pdf),pages=pages,replies=(out/'build/responses_cylinder_grid_cn.pdf').relative_to(R).as_posix(),latex_archive=(out/'LASTFit_Cylinder_Grid_LaTeX_Source.zip').relative_to(R).as_posix(),review_counts=response['review_counts'],original_quotes_sha256=qsha,readiness='draft_pending_visual_review',medium_recomputed=False,new_coarse_fine_convergence_verified=True,formal_three_grid_order_claimed=False,frequency_frames_fft_modified=False)
 dump(out/'DELIVERY_MANIFEST.json',delivery);dump(R/'revision/current_delivery.json',delivery)
 print(json.dumps(delivery,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
