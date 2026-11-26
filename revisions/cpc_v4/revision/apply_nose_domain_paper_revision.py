"""Use the approved 30x101x40 nose archive and mark lexical changes versus v3."""
from pathlib import Path
import sys,re,json,hashlib,shutil,csv
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from prepare_gcl_manuscript import clean,argument
from prepare_approved_figure_manuscript import marked_words,figure,revision_html
D=R/'revision';H=D/'history/pre_nose_domain_paper_20261126';H.mkdir(exist_ok=True)
MAIN=R/'cpc_new_CPCstyle_CPC_v4.tex'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def env(text,name,label):
 return next(m for m in re.finditer(r'\\begin\{'+name+r'\}.*?\\end\{'+name+r'\}',text,re.S) if r'\label{'+label+'}' in m[0])
def caption(s):
 m=re.search(r'\\caption\{',s);return argument(s,m.end()-1)[0]

def main():
 assert not (D/'nose_domain_manuscript_changes.json').exists(),'Already applied'
 for name in ['cpc_new_CPCstyle_CPC_v4.tex','revision/reviewer_progress.json','revision/review_items.json','revision/responses_approved_figure_cn.json','revision/completed_responses_cn.json','revision/逐字修订对照.html','revision/审稿意见逐条任务表.csv','revision/current_delivery.json']:
  p=R/name;q=H/name;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
 marked=MAIN.read_text(encoding='utf8');old=clean(marked);base=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf8')
 case=R/'results/five_degree_deep_search/recovered_nose5_30x101x40';audit=json.loads((case/'comparison_report.json').read_text(encoding='utf8'))
 assert audit['visual_review_status']=='PASS' and audit['physical_grid']==[30,101,40]
 for name,expected in audit['exports_sha256'].items():assert sha(R/name)==expected
 for item in audit['source_files']:assert sha(case/'source_field'/Path(item['path']).name)==item['sha256']
 frozen={str(p.relative_to(R)):sha(p) for p in (R/'Figure').iterdir() if p.is_file()}
 for name in ['inputs/historical_hifire_series.json','results/available_restart_audit/circular_cylinder_midspan.npz','figures_new/short_completion/cylinder_temperature_threeway_wall_intrusion_repaired.pdf']:
  frozen[name]=sha(R/name)
 start=marked.index(r'\subsection[Blunt Cone');end=marked.index(r'\section{Three-Dimensional Application',start)
 bs=base.index(r'\subsection[Blunt Cone');be=base.index(r'\section{Three-Dimensional Application',bs)
 baseline=base[bs:be];paragraphs=[x for x in baseline.split('\n',1)[1].split('\n\n') if x.strip() and not x.lstrip().startswith('\\')]
 p1=paragraphs[0];p2=paragraphs[1];p3=paragraphs[2]
 new1=r'''The blunt-cone comparison considers the spherical-nose region under asymmetric flow conditions. The nominal reference configuration follows \citet{Li08}: a spherical-nosed cone with nose radius $r_n$, half-cone angle $\theta_h=5^\circ$, and angle of attack $1^\circ$. Lengths in this subsection are nondimensionalized by $r_n$. The nominal reference conditions are $Re_n=\rho_\infty u_\infty r_n/\mu_\infty=10,000$, $M_\infty=6$, $T_\infty=79~{\rm K}$, $T_w=294~{\rm K}$, $\gamma=1.4$, and $Pr=0.72$.'''
 new2=r'''The recovered field used in Figure~\ref{fig:cone_pressure_compare} contains $31\times101\times41$ saved nodes. Removing one polar ghost row and one circumferential duplicate leaves $30\times101\times40$ physical nodes. The wall coordinates lie on a unit spherical nose, ending at the connection position for a $5^\circ$ cone. The available domain is $0.02514\le s/r_n\le1.48353$; no straight-cone segment is saved. Here $s$ is the actual wall arc length measured from the nose. The wall pressure is sampled on the two opposite meridians in the angle-of-attack plane. Stored pressure is converted to $p_w/p_\infty$ by the factor $\gamma M_\infty^2=50.4$, consistent with the saved ratio $\rho T/p$. The saved wall-temperature ratio is approximately $3.72152$.'''
 new2b=r'''Figure~\ref{fig:cone_mesh} retains the original grid and flow images for qualitative context. The $120\times151\times40$ repository example is a separate dataset. The exact original production configuration, source revision, and complete convergence history for the recovered nose field have not been located. Its saved interior $\mathrm{d}U_1$--$\mathrm{d}U_5$ fields have a maximum magnitude of approximately $1.03\times10^{-9}$. This record does not replace a new residual or convergence test of the repaired solver. The data-source distinctions are retained in Section~\ref{sec:reproducibility}.'''
 f8=figure(old,'fig:cone_mesh')[0];c8=r'''Blunt-cone benchmark at $1^\circ$ angle of attack: (a) the original shock-fitting computational grid and (b) the original steady wall-pressure distribution with velocity contours on the streamwise cross-section. The numerical scales labeled $U$ and $P$ are retained. These images provide qualitative context; Figure~\ref{fig:cone_pressure_compare} uses the recovered nose-region field over its actual coordinate range.'''
 m=re.search(r'\\caption\{',f8);_,j=argument(f8,m.end()-1)
 f8=f8[:m.start()]+r'\caption{'+marked_words(caption(figure(base,'fig:cone_mesh')[0]),c8)+'}'+f8[j:]
 new3=r'''Figure~\ref{fig:cone_pressure_compare}(a,b) compares the leeward and windward wall pressures with the solid numerical curves in Figure~3 of \citet{Li08}. Each reference panel is independently calibrated from its labeled ticks. The comparison is restricted to the recovered nose domain; neither dataset is extrapolated downstream. Table~\ref{tab:cone_pressure_error} uses 61 equally spaced evaluation stations over $0.05\le s/r_n\le1.45$, within the common data range. These interpolated stations are not independent measurements. The range-relative RMS differences are $0.158\%$ and $0.145\%$ for the leeward and windward meridians, respectively.'''
 new3b=r'''Figure~\ref{fig:cone_pressure_compare}(c) compares the windward-minus-leeward pressure difference, $\Delta\bar p_w=(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$. The recovered difference uses the original common wall stations without filtering. Each digitized reference pressure is reconstructed independently before subtraction. The pressure-difference RMS discrepancy is $0.01498$, and the maximum absolute discrepancy is $0.03247$ on the declared evaluation grid. The sampled peak is approximately $1.543$, compared with $1.553$ from the reference reconstruction. These values describe agreement with digitized numerical curves over the nose region, not experimental uncertainty or accuracy over the unsaved downstream cone.'''
 tb=env(base,'table','tab:cone_pressure_error')[0]
 nt=r'''\begin{table}[!htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{4.5pt}
\renewcommand{\arraystretch}{1.08}
\caption{CAPTION}
\label{tab:cone_pressure_error}
\begin{tabular}{@{}ccccccc@{}}
\toprule
Quantity & Section & $s/r_n$ range & $N$ & MAE & RMS & RRE \\
\midrule
LEE
WIND
\bottomrule
\end{tabular}
\end{table}'''
 nt=nt.replace('CAPTION',marked_words(caption(tb),r'Nose-region wall-pressure differences from the digitized numerical reference of \citet{Li08}. The evaluation interval is $0.05\le s/r_n\le1.45$.'))
 for key,side,mae,rms,rre in [('LEE','Leeward','0.05735','0.06757','0.158'),('WIND','Windward','0.05021','0.06169','0.145')]:
  oldrow=next(x for x in tb.splitlines() if '& '+side+' &' in x)
  row=r'$P_w/P_\infty$ & '+side+r' & $[0.05,\,1.45]$ & 61 & '+mae+' & '+rms+r' & $'+rre+r'\%$ \\'
  nt=nt.replace(key,marked_words(oldrow,row))
 nt=nt.replace('$s/r_n$ range',r'\rev{$s/r_n$} range')
 c9=r'''Nose-region wall-pressure comparison: (a) leeward and (b) windward meridians; (c) windward-minus-leeward pressure difference. Red solid lines use the recovered $30\times101\times40$ field. Blue dashed lines follow the independently digitized solid numerical curves in Figure~3 of \citet{Li08}. Only the available domain, ending at $s/r_n=1.48353$, is shown. No downstream values are extrapolated, and the recovered curves are not filtered or aligned to the reference.'''
 f9=r'''\begin{figure}[!htbp]
  \centering
  \includegraphics[width=\textwidth]{figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.pdf}
  \caption{'''+marked_words(caption(figure(base,'fig:cone_pressure_compare')[0]),c9)+r'''}
  \label{fig:cone_pressure_compare}
\end{figure}'''
 section=r'\subsection[Blunt Cone at 1 degree Angle of Attack]{Blunt Cone at $1^\circ$ Angle of Attack}'+'\n'+marked_words(p1,new1)+'\n\n'+marked_words(p2,new2)+'\n\n'+marked_words('',new2b)+'\n\n'+f8+'\n\n'+marked_words(p3,new3)+'\n\n'+marked_words('',new3b)+'\n\n'+nt+'\n\n'+f9+'\n\n'
 marked=marked[:start]+section+marked[end:]
 # Reproducibility source rows and provenance must describe the new plotted data.
 oldclean=clean(marked)
 row=next(x for x in oldclean.splitlines() if x.startswith('Blunt cone at $1^\\circ$ incidence &'))
 newrow=r'Blunt cone at $1^\circ$ incidence & $120\times151\times40$ & Configuration, grid, flow/shock restart, and steady field & Separate example; Figure~\ref{fig:cone_pressure_compare} uses the recovered $30\times101\times40$ nose field \\'
 # This existing v4 table is already a revision block; replace only its exact row.
 assert row in marked
 marked=marked.replace(row,newrow)
 text=clean(marked);a=text.index('The source-based figure revisions additionally');b=text.index('\n\n',a)
 oldp=text[a:b]
 newp=r'''The source-based figure revisions provide extracted curves, source-file hashes, and plotting scripts. The recovered nose field used in Figure~\ref{fig:cone_pressure_compare} has four pieces and $31\times101\times41$ saved nodes. Its $30\times101\times40$ physical grid covers only $s/r_n\le1.48353$. Raw fields, opposite-meridian pressure profiles, and the comparison script are preserved with the source package. The exact original production configuration and convergence history remain unverified. The previously recovered $200\times151\times40$ seven-degree archive is not used for this comparison. A separate parabolic perturbation field with $181\times241\times8$ nodes is not substituted for the reported $181\times161\times8$ response dataset.'''
 # Locate the marked paragraph by its clean prefix and the surrounding blank lines.
 paras=marked.split('\n\n');ids=[i for i,v in enumerate(paras) if clean(v).startswith('The source-based figure revisions additionally')]
 assert len(ids)==1
 oldbase=next((x for x in base.split('\n\n') if 'The source-based figure revisions' in x),'')
 paras[ids[0]]=marked_words(oldbase,newp);marked='\n\n'.join(paras)
 MAIN.write_text(marked,encoding='utf8');cleaned=clean(marked)
 for oldvalue in ['0.481','0.552','0.0300','0.0359',r'$2.6\%$']:
  assert oldvalue not in cleaned[cleaned.index(r'\subsection[Blunt Cone'):cleaned.index(r'\section{Three-Dimensional Application')],oldvalue
 assert 'cone_primary_leeward.pdf' not in marked
 page=revision_html(base,cleaned).replace('图4(c)已采用作者确认的三组温度等值线。','图4(c)保留确认的温度图；图9采用30×101×40圆头场并限定实际范围。')
 (D/'逐字修订对照.html').write_text(page,encoding='utf8')
 # Synchronise the original 31-item tracker; do not fabricate full completion.
 progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf8'))
 updates={
 'R1.2b':dict(state='partial',completed=['已找回与原稿网格记录一致的30×101×40圆头场，明确31×101×41保存节点中的极轴ghost及周期重复；图9只比较s/r_n≤1.48353，120×151×40示例单独说明。'],remaining=['原生产配置、源码版本及完整收敛历史仍待核实；30点的空间解析度仍需独立网格收敛证据。']),
 'R1.9a':dict(state='partial',completed=['图9采用找回的30×101×40圆头场，对比两面压力及迎风减背风压差，范围限定实际圆头域；0.05至1.45的61评价站位上，两面范围归一化RMS差异约0.158%和0.145%，压差RMS差异0.01498；旧0.481%/0.552%及全域2.6%比较退出当前稿。'],remaining=['对应圆头场的准确原生产配置和完整收敛历史仍待核实；不将有限圆头段比较写成全长或修复后求解器生产验收。']),
 'R1.M09':dict(state='partial',completed=['图8恢复原网格/云图并保留U、P的完整数值色标；图4(c)保留14级温度等值线及重建说明。'],remaining=['图6的181×161×8原始扰动场及其等值线设置仍待匹配。'])}
 evidence='results/five_degree_deep_search/recovered_nose5_30x101x40/comparison_report.json'
 for v in progress['entries']:
  if v['ID'] in updates:v.update(updates[v['ID']],evidence=evidence)
 counts={k:sum(v['state']==k for v in progress['entries']) for k in ['complete','partial','long_compute_hold']}
 assert counts==dict(complete=18,partial=11,long_compute_hold=2)
 progress.update(counts=dict(complete=18,awaiting_figure_QA=0,partial=11,long_compute_hold=2),updated='2026-11-26',current_manuscript_pdf='output/pdf/manuscript_v4_nose_domain_revision.pdf',current_cone_figure='figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.pdf')
 (D/'reviewer_progress.json').write_text(json.dumps(progress,ensure_ascii=False,indent=2),encoding='utf8')
 book=json.loads((D/'review_items.json').read_text(encoding='utf8'))
 for v in book['items']:
  if v['ID'] in updates:v.update(updates[v['ID']],evidence=evidence)
 book.update(current_PDF=progress['current_manuscript_pdf'],progress_counts=progress['counts'],current_cone_figure=progress['current_cone_figure'])
 (D/'review_items.json').write_text(json.dumps(book,ensure_ascii=False,indent=2),encoding='utf8')
 record=dict(previous_tex_sha256=sha(H/'cpc_new_CPCstyle_CPC_v4.tex'),marked_tex_sha256=sha(MAIN),
  nose_field_domain=audit['domain_s'],metric_range=[.05,1.45],metrics=audit['metrics'],figure=progress['current_cone_figure'],figure_sha256=sha(R/progress['current_cone_figure']),
  counts=counts,original_Figure_and_frozen_inputs_sha256=frozen,production_runs_launched=False,solver_modified_this_step=False,scope='Figure9 nose-region comparison, text/table/provenance and matching review tracker; Figure8 original images retained.')
 (D/'nose_domain_manuscript_changes.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
 for p,expected in frozen.items():assert sha(R/p)==expected
 print(json.dumps(dict(tex_sha256=record['marked_tex_sha256'],counts=counts,actual_domain=audit['domain_s'],figure=record['figure']),ensure_ascii=False))
if __name__=='__main__':main()
