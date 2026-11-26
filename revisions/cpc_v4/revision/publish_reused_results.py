"""Publish only after paper, figures, progress and static case QA."""
from pathlib import Path
import json,hashlib,zipfile,re,csv,html,shutil
R=Path(__file__).resolve().parents[1];D=R/'revision'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
q=json.loads((D/'reused_results_pdf_checks.json').read_text(encoding='utf-8'))
tex=R/'cpc_new_CPCstyle_CPC_v4.tex';pdf=R/'output/pdf/manuscript_v4_reused_results.pdf'
assert q['visual_review_status']=='PASS' and sha(tex)==q['tex_sha256'] and sha(pdf)==q['pdf_sha256']
casecheck=json.loads((D/'required_cases_checks_20261126.json').read_text(encoding='utf-8'))
assert casecheck['status']=='PASS' and casecheck['case_count']==11 and casecheck['no_MPI_or_solver_or_pilot_launched']
progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf-8'))
assert progress['counts']==dict(complete=19,awaiting_figure_QA=0,partial=10,long_compute_hold=2)
pq=json.loads((D/'reviewer_progress_reused_pdf_checks.json').read_text(encoding='utf-8'))
assert pq['visual_review_status']=='PASS'
reply_qa=json.loads((D/'completed_responses_cn_pdf_checks.json').read_text(encoding='utf-8'))
assert reply_qa['visual_review_status']=='PASS'
book=json.loads((D/'review_items.json').read_text(encoding='utf-8'))
quotes=lambda o:sha_quotes(o)
def sha_quotes(o):return hashlib.sha256(json.dumps({x['ID']:x['原文'] for x in o['items']},ensure_ascii=False,sort_keys=True).encode()).hexdigest()
assert sha_quotes(book)=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
lookup={x['ID']:x for x in progress['entries']}
labels={'complete':'已完整完成','partial':'部分完成','long_compute_hold':'待主要长算'}
for item in book['items']:
    x=lookup[item['ID']]
    item['当前状态']=labels[x['state']]+'。'+'；'.join('已完成：'+a for a in x['completed'])+'；'+'；'.join('未完成：'+a for a in x['remaining'])
    item['已完成证据']=x['evidence'];item['对应补算case']='; '.join(x.get('case_directories',[]))
book.update(mode='existing_results_added_and_minimal_cases_prepared',progress_counts=progress['counts'],
 long_case_directories=11,long_production_runs_launched=False,current_PDF='output/pdf/manuscript_v4_reused_results.pdf',
 current_case_pack='Long_Calculation_Cases/Required_20261126',long_case_directory_fields_are_legacy_candidates=False)
assert sha_quotes(book)=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
(D/'review_items.json').write_text(json.dumps(book,ensure_ascii=False,indent=2),encoding='utf-8')
keys=list(dict.fromkeys(k for x in book['items'] for k in x))
with (D/'审稿意见逐条任务表.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(book['items'])
lines=['# 审稿意见逐条执行对照','','当前31项：19项完整完成、10项部分完成、2项主要待长算。',
 '当前论文为[已有结果补充红字稿](../output/pdf/manuscript_v4_reused_results.pdf)，补算只认[11个独立case当前包](../Long_Calculation_Cases/Required_20261126/README_先读.md)。所有case未启动；旧33目录为历史备选。',
 '无参照温度三联图已撤下。圆柱补谱方法/实验归一化热流参考与几何标定后的14级温度等值线；温度剖面或脱体距定量参照仍未完成。钝锥两侧压力重新独立读图，压差范围归一化差异约2.6%；旧粗采样18.42%撤回。旧频率、帧和FFT冻结。','']
for x in progress['entries']:
    lines += ['## '+x['ID']+'：'+x['concern'],'','状态：'+labels[x['state']],'']
    lines += ['> '+line for line in x['original'].splitlines()]+['']
    lines += ['<span style="color:#c00000">已完成：'+html.escape(a)+'</span>\n' for a in x['completed']]
    lines += ['未完成：'+a+'\n' for a in x['remaining']]
    lines += ['证据：`'+x['evidence']+'`','']
    if x.get('case_directories'):lines += ['对应case：'+', '.join('`'+c+'`' for c in x['case_directories']),'']
(D/'审稿意见逐条对照.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

zipname=R/'output/LASTFit_CPC_v4_Centerline_Calibrated_LaTeX_Source.zip'
assert not zipname.exists(),'Do not overwrite a published package'
clean=D/'manuscript_reused_results_clean.tex'
paths=[tex,clean,D/'manuscript_pointwise_clean.tex',D/'逐字修订对照.html',D/'reused_results_manuscript_manifest.json',D/'reused_results_manuscript_changes.json',R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex']
paths += [p for p in (R/'Figure').iterdir() if p.is_file()]
for name in re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}',clean.read_text(encoding='utf-8')):
    p=R/name;assert p.is_file(),name;paths.append(p)
paths += [p for p in (R/'inputs/pointwise_sources').rglob('*') if p.is_file() and p.suffix in ['.dat','.csv','.json','.npz','.py']]
paths += [D/n for n in ['pointwise_plot_style.py','plot_pointwise_figures.py','plot_pointwise_provenance_figures.py','analyze_pointwise_curves.py','render_lexical_revision.py','prepare_gcl_manuscript.py','update_reused_results_manuscript.py','reextract_li_primary_curves.py','reconstruct_li_pressure_lines.py','reextract_cylinder_heat_reference.py','cylinder_reference_geometry_heatflux.py','calibrate_temperature_wall_centerlines.py','extract_temperature_full_reference.py','plot_temperature_full_comparison.py','finalize_primary_comparisons.py','plot_final_primary_comparisons.py','圆柱可补充对比参数_原文核查.md']]
paths += [R/'results/available_restart_audit'/n for n in ['circular_cylinder_midspan.npz','restart_inventory_and_shape_checks.json']]
paths += [p for p in (R/'inputs/reference_comparison').iterdir() if p.is_file()]
paths += [R/'results/reference_comparison_details/cylinder_reference_point_differences.csv']
for folder in ['inputs/reference_reextraction','results/temperature_comparison_full','results/temperature_centerline_audit','results/cylinder_reference_details','results/primary_reference_comparisons']:
    paths += [p for p in (R/folder).iterdir() if p.is_file() and 'WITHDRAWN' not in p.name]
paths += [R/'results/pointwise_short/plot_curves.npz',D/'已完成审稿意见逐条回复_中文.md']
paths += [R/'inputs/historical_hifire_series.json',R/'results/portability_short_02/analysis.json',D/'reviewer_progress.json']
readme='''Matched CPC v4 working revision, with lexical redline against v3.
Compile cpc_new_CPCstyle_CPC_v4.tex twice with XeLaTeX; elsarticle and Times New Roman required.
Retained v3 words are black; additions/replacements red; deletions are shown in revision/逐字修订对照.html.
The cylinder pressure image and 0.147% numerical-reference table are preserved.
The unsupported temperature/derivative plate was withdrawn. The cylinder panel now compares all fourteen
source-resolved temperature levels with the lower Zhong half only. One source-only affine calibration uses
printed wall/outlet stroke centres and the stagnation axis; no individual isotherm is moved.
Near-wall unresolved reference strokes are not invented. Normalized heat-transfer profiles and eight readable
experimental markers are compared with Kopriva Figure8; this is not an absolute heat-flux error claim.
The cone plot uses independently re-extracted solid pressure lines before subtraction (range-relative discrepancy about2.6%).
Legacy coarse Li files are retained only as historical inputs and are superseded for current comparison.
These are archived-data comparisons, not new converged production results or experimental-uncertainty estimates.
Raw plotted cylinder NPZ/CSV and plotting/style scripts are included. Scripts retain a local Python package
lookup; adjust that package location on another machine. Extraction from the original binary records needs
the locked dd59 example/circular_cylinder/restart source, whose file hashes are recorded.
Historical forcing frequencies, old frames and FFT results are unchanged.
The saved vectors and tabulations can be replotted without a CFD solve. With Python numpy,
matplotlib, Pillow and PyMuPDF available, the current comparison drawing order is:
extract_temperature_full_reference.py, plot_temperature_full_comparison.py, cylinder_reference_geometry_heatflux.py,
finalize_primary_comparisons.py, plot_final_primary_comparisons.py.
Raw primary-source scans and separately reconstructed pressure/heat-flux curves are cached.
Final temperature normalization uses zhong1998_wall_centerline_registration.json. The older
lower_geometry_registration.json is retained only for the original source-stroke exclusion mask.
The manuscript-generation script is an audit source for the full revision workspace;
compiling the included final TeX directly does not need the revision history.
Status: 19/31 whole comments complete. Quantitative cylinder temperature-profile/stand-off reference, physical NS/LNS,
grid studies and other items remain pending.
The 11 required calculation folders are delivered separately and have not been started.
'''
with zipfile.ZipFile(zipname,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(set(paths)):z.write(p,p.relative_to(R).as_posix())
    z.writestr('README_SOURCE.txt',readme)
with zipfile.ZipFile(zipname) as z:
    assert z.testzip() is None and z.read(tex.name)==tex.read_bytes()
    assert all(z.read(p.relative_to(R).as_posix())==p.read_bytes() for p in set(paths))
manifest=dict(current_tex=tex.name,tex_sha256=sha(tex),pdf=str(pdf.relative_to(R)).replace('\\','/'),pdf_sha256=sha(pdf),pages=q['pages'],
 latex_archive=str(zipname.relative_to(R)).replace('\\','/'),latex_archive_sha256=sha(zipname),
 visual_review_status='PASS',progress_counts=progress['counts'],case_pack='Long_Calculation_Cases/Required_20261126',case_count=11,
 source_case_build_archive='code/LASTFit_dd59_portability_checked_source.zip',
 production_runs_launched=False,frequency_sampling_postprocessing_changed=False)
(D/'reused_results_paper_delivery.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
delivery=json.loads((D/'delivery_manifest.json').read_text(encoding='utf-8'))
delivery.update(current_manuscript_pdf=manifest['pdf'],current_latex_archive=manifest['latex_archive'],tex_sha256=sha(tex),pdf_sha256=sha(pdf),pdf_pages=q['pages'],
 paper_delivery_manifest='revision/reused_results_paper_delivery.json',readiness='Working revision:19/31 complete; reference data, physical long runs and Linux target verification remain pending',
 current_case_pack=manifest['case_pack'],long_case_directories=11,long_production_runs_launched=False)
(D/'delivery_manifest.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2),encoding='utf-8')

readme_cn=f'''# CPC v4 返修工作区

当前论文：[{q['pages']}页红字稿](output/pdf/manuscript_v4_reused_results.pdf)、[匹配LaTeX源包](output/LASTFit_CPC_v4_Centerline_Calibrated_LaTeX_Source.zip)、[逐字修订对照](revision/逐字修订对照.html)。只将新增/替换词句标红，保留文字为黑色；删除在HTML中用红色删除线记录。

审稿31项：**完整完成19项、部分完成10项、主要待长算2项**。详见[中文逐条回复PDF](output/pdf/已完成审稿意见逐条回复_中文.pdf)、[红字进度PDF](output/pdf/审稿意见完成进度_红字版.pdf)、[HTML](revision/审稿意见完成进度_红字版.html)和[逐条任务表](revision/审稿意见逐条任务表.csv)。仍是返修工作稿。圆柱补入热流比较，但审稿明确建议的温度剖面/脱体距外部定量参考尚缺，R1.9b仍为部分完成。

## 本轮已有结果补入正文

- 原压力图、原表及0.147%数值参考比较不变，追加既有47个数值参考点的最大点差0.006776及74.40°位置。图4(b)对比Kopriva图8谱方法归一化热流和8个可辨认实验点；数值热流形状RRE约0.8%，不声称实验吻合或绝对热流误差。
- 图4(c)只标定Zhong图16下半幅，排除上半幅另一方法，提取原图14级可辨温度线，补足回折与出口分支。双方共用(x−x_n)/R=-0.54至1、y/R=-2.70至0及相同比例；采用壁面/出口粗线中心线及驻点轴一次标定，修正把内边缘当成壁面造成的偏移，未逐线移动。印刷数字的短缺口仅按邻接参考线插接，近壁混并段不按计算曲线补画。无参照温度三联图撤下。
- 图9(c)比较迎风减背风压差与Li参考。文献两幅图独立刻度标定、逐线重建后相减；本方法用原始共同站位，未滤波。61个评价站位MAE=0.0300、RMS=0.0359、范围归一化差异约2.6%；旧粗采样18.42%撤回。读图精度不当作实验不确定度。
- HIFiRE明确排序帧序号时间、双递增文件编号及E-4相对窗口；不把相对标签冒称绝对起点，不声称下游周期化。输入频率、旧帧及FFT均未改。
- 补充39个原生输入短检查及GNU Make干运行的实际范围；Linux原生环境及优化性能未冒称通过。

## 当前长算包：11个case，均未启动

**当前只认[Required_20261126/README_先读.md](Long_Calculation_Cases/Required_20261126/README_先读.md)和[case索引](Long_Calculation_Cases/Required_20261126/case索引.csv)。** 旧33目录及旧计划保留为历史备选，不能批量默认执行。

1. 圆柱三网格稳态3个case，作为唯一空间收敛家族。
2. 紧凑抛物前缘共同基流、三个NS幅值及一份LNS，共5个case。
3. 攻角1°钝锥三维共同基流和NS/LNS，共3个case。

每个case有独立输入、原配置、修复源包、检查版程序、构建与运行/验收脚本和分析约定。中网格圆柱、抛物前缘与三维钝锥父case已暂存旧重启作初值，未伪造accepted_baseflow；子case必须等真实基流验收才能接收同一份数据。所有Run门槛仍阻止未验收启动。

出口影响先短查实际分支再定是否增加旧目标长对照；dt/2、dt/4及额外完整计时按证据触发。本轮未调用MPI、Preflight、Pilot或Run。条件项和复用依据见[范围复核](revision/重新定位_必要补算与结果复用.md)。

## 代码与验证范围

唯一基准为dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13。核心数学修复仍以code/LASTFit_implicit_repair及原Taylor/GCL/时间短测为依据；当前11-case包采用code/LASTFit_portability_repair的接口修复检查构建，生产源只额外改变Read_Para和Makefile，未改变非线性/AD数学源。检查构建不作为性能数据。

code/LASTFit_outlet_control只是旧目标压力实验控制，不替代正确目标默认求解器。历史版本和既有交付不覆盖；本轮匹配关系见revision/reused_results_paper_delivery.json。
'''
(R/'README.md').write_text(readme_cn,encoding='utf-8')
rootread=R/'Long_Calculation_Cases/README_补算顺序.md'
rootread.write_text('''# 当前补算入口已缩减为11个case

请使用[Required_20261126/README_先读.md](Required_20261126/README_先读.md)和[case索引](Required_20261126/case索引.csv)。3个圆柱稳态、5个抛物前缘基流/响应、3个有攻角钝锥三维基流/响应，均未启动。

所有case完整静态校验通过；真实基流、网格/资源、dt和有限时间窗口仍需先导验收。出口旧目标影响及时间细化为检查后决定的条件项，不先展开长算目录。

原33个L01-L10目录保留为历史备选；不要按旧顺序逐一执行。已找到的HIFiRE三幅值历史场和圆柱温度原场先复用。范围依据见[复核报告](../revision/重新定位_必要补算与结果复用.md)。
''',encoding='utf-8')
for p in [R/'Long_Calculation_Cases/cases_manifest.json',R/'Long_Calculation_Cases/execution_scope_reaudit.json']:
    obj=json.loads(p.read_text(encoding='utf-8'));obj['current_required_pack']='Required_20261126';obj['current_required_case_count']=11
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
plan=D/'重新定位_必要补算与结果复用.md';s=plan.read_text(encoding='utf-8')
notice='\n> 当前落实（2026-11-26）：已在 `Long_Calculation_Cases/Required_20261126` 准备11个独立case。空间收敛选择圆柱家族；抛物前缘使用81×51×8共同基流；三维例选择已有匹配重启的120×151×40、攻角1°钝锥。下列优先方案中的“合并空间家族”只是复核时备选。所有case未启动。圆柱新增归一化热流外部比较与几何标定的14级温度等值线；审稿所建议温度剖面/脱体距外部定量标量仍未完成。钝锥参考已重新独立读图，旧粗采样压差18.42%撤回。\n'
if notice not in s:s=s[:s.index('\n')+1]+notice+s[s.index('\n')+1:]
plan.write_text(s.replace('后续完成图稿QA与正文逐字红字同步','可读温度原场只作来源记录；无外部定量参照的温度/导数图已撤下，不能记作审稿定量比较完成').replace('不冒称已纳入当前发布PDF','不把无参照温度曲线纳入当前稿冒充验证'),encoding='utf-8')
version=R/'code/CURRENT_CODE_VERSION.json';obj=json.loads(version.read_text(encoding='utf-8'))
obj['required_case_pack_build']=dict(path='LASTFit_portability_repair',exe='build_clean/SFSolver.exe',sha256='f4d07fd5f080e68258711f17183ef85b92acf344b70a4a1c02e1202d64b26337',production_ready=False,mathematical_parent='LASTFit_implicit_repair',interface_validation='results/portability_short_02/analysis.json')
version.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
