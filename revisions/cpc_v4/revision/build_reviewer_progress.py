from pathlib import Path
import json,hashlib,re,html,datetime
R=Path(__file__).resolve().parents[1];D=R/'revision';source=json.loads((D/'review_items.json').read_text(encoding='utf-8'))
quotes={x['ID']:x['原文'] for x in source['items']}
assert hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest()=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
done={'R1.1b','R1.1d','R1.1f','R1.2a','R1.4a','R1.7','R1.M01','R1.M02','R1.M03','R1.M04','R1.M05','R1.M06','R1.M11'}
plot_items={'R1.5','R1.9a','R1.M07','R1.M08','R1.M10'}
qa=D/('reused_results_pdf_checks.json' if (D/'reused_results_pdf_checks.json').exists() else 'pointwise_pdf_checks.json');qa_pass=False
if qa.exists():
    q=json.loads(qa.read_text(encoding='utf-8'))
    qa_pass=q.get('visual_review_status')=='PASS' and q.get('tex_sha256')==hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest()
if qa_pass:done|=plot_items
reuse_qa=qa_pass and qa.name=='reused_results_pdf_checks.json'
if reuse_qa:done|={'R1.4b'}
actions={
'R1.1a':([],['两站位定量响应和原3.90%差异定位：待同基流、时间步与幅值长算。'],['L04','L05','L06'],'results/operator_taylor/acceptance_implicit_01/analysis.json'),
'R1.1b':(['统一实际NS原函数与AD切线、出口/极轴；提供可再生成命令；13配置Taylor验证通过。'],[],[],'code/LASTFit_implicit_repair/repair_manifest.json'),
'R1.1c':(['RK4起步、AB4历史强迫与H′推进已修正；4组时间短测通过，正文给出算法。'],['原生产步长/窗口溯源与物理时间步独立性仍待补。'],['L05'],'revision/LNS时间推进修复与短验证.md'),
'R1.1d':(['正文和附录补了NS/AD差、Taylor余项及基态差的实际判据和验收结果。'],[],[],'revision/implicit_manuscript_changes.json'),
'R1.1e':(['残差和激波加速度的Taylor余项已验证：13配置、780项。'],['至少三幅值的实际NS−LNS误差标度未算。'],['L06'],'results/operator_taylor/acceptance_implicit_01/analysis.json'),
'R1.1f':(['明确并统一平滑LF谱半径、全局上界及其生成切线；原生检查通过。'],[],[],'code/LASTFit_implicit_repair/src/Shared_Linear_Maps.f90'),
'R1.1g':(['三维非轴对称极轴/MPI局部算子验证已做。'],['真正三维非轴对称物理LNS−NS响应仍待长算；当前采用已有匹配重启的攻角钝锥成对算例，不自动再加HIFiRE长算，也不以局部测试替代。'],['L07'],'results/operator_taylor/acceptance_implicit_01/analysis.json'),
'R1.2':([],['真实粘性流场三网格收敛仍待长算；几何细化和零步初始化不计作完成此要求。'],['L02','L03'],'inputs/production_designs_v4/manifest.json'),
'R1.2a':(['修复保守时空度量和自由来流保持；25曲线网格、直角对照及相关短测试通过，正文已同步。'],[],[],'results/C02_repair/runs/acceptance_03/analysis.json'),
'R1.2b':(['核对恢复场的201×151×41输出范围；识别极轴ghost和周期重复，物理网格为200×151×40；单独说明120×151×40示例。'],['鼻部和壁压解析度仍需真实网格收敛；不把相近存档当成同一迭代快照。'],['L03'],'results/pointwise_short/cone_representation_checks.json'),
'R1.3':(['谱幅归一化、有限帧窗口和线性/非线性判据的表述已收紧。'],['按作者要求，频率、旧采样及旧后处理保持冻结；未重提旧谱。'],[],'revision/manuscript_implicit_clean.tex'),
'R1.4a':(['补Lref=1 m及长度、时间、压力/坐标的量纲换算约定。'],[],[],'revision/出口极轴及生产输入量纲核查.md'),
'R1.4b':(['正文明确输入相位关系及帧数/间隔所决定的频率分辨率。'],['按作者要求，暂不改输入频率、旧FFT和旧图；不能记成已完成数据重处理。'],[],'revision/manuscript_implicit_clean.tex'),
'R1.4c':(['撤去未经证实的周期化结论并说明有限窗口限制。'],['原时间原点核查及真实周期响应证据仍待补。'],['L07'],'revision/出口极轴及生产输入量纲核查.md'),
'R1.5':(['压力、快声波振幅和峰值系数定义已统一；重新核实抛物前缘图用p/p∞，换算因子315有原CSV对照。'],[] if qa_pass else ['新图和相应正文等待统一风格/排版终检。'],[],'results/pointwise_short/pressure_normalization_check.json'),
'R1.6':(['修复目标压力尺度与ALE分支；共享NS/AD及零压差/松弛/透传短检查通过。'],['保持其余离散不变的原目标/修正目标影响对照仍待长算。'],['L08'],'revision/出口极轴及生产输入量纲核查.md'),
'R1.7':(['补齐差分系数、闭合和黏性构造，修正特征矩阵、隐式结构及其适用范围。'],[],[],'revision/manuscript_implicit_clean.tex'),
'R1.8':(['已完成GMRES真实残差/缓存/MPI向量长度修复及13组短验收；说明LNS用途不等于速度优势。','各case已配独立Linux构建副本的MPI_Bcast显式接口/Makefile规范化脚本；静态准备检查通过，不冒称Linux原生验收。'],['Linux目标编译器/MPI环境的干净构建与运行仍待验收。','实际墙钟、总MPI作业内存、NS/LNS同精度成本与MPI扩展待长算。'],['L01','L09','L10'],'revision/隐式路线修复与生产准备报告.md'),
'R1.9a':(['原壁压曲线复算与旧表相符；新图加了逐参考点差值面板，未改原压力数据。'],[] if qa_pass else ['新图等待最终排版核对。'],[],'results/pointwise_short/curve_analysis.json'),
'R1.9b':(['只补实验出处；原圆柱0.147%数值参考比较、原图和原表保持不变；额外9点比较已撤回。'],['脱体距或停滞线温度的外部定量比较待新稳态结果或匹配原场。'],['L02'],'revision/history/withdrawn_extra_cylinder_analysis/README.md'),
'R1.M01':(['明确Zhong/Dong三维五阶椭圆锥先例与Chen/Fu隐式线松弛贡献。'],[],[],'revision/final_text_audit.json'),
'R1.M02':(['统一M∞及局部/相对Mach记号。'],[],[],'revision/final_text_audit.json'),
'R1.M03':(['补黏度系数单位；S*=110.4 K与基准代码一致。'],[],[],'revision/final_text_audit.json'),
'R1.M04':(['区分激波H、总焓Htot、分布函数g(η)和壁距h。'],[],[],'revision/final_text_audit.json'),
'R1.M05':(['按实际代码定义MPI局部平均绝对更新范数、采样范围及归一化，并说明它不是真实RHS范数。'],[],[],'revision/final_text_audit.json'),
'R1.M06':(['明确6026.6为Lref=0.1 m上的Re；给出明确气体常数下可重建的ρ∞、p∞，不冒称找回历史配置。'],[],[],'revision/parabola_dimensional_reconstruction.json'),
'R1.M07':(['已找到原曲线、复算原表，重绘覆盖所有表列比较区间。'],[] if qa_pass else ['新图等待统一风格/排版终检。'],[],'results/pointwise_short/parabola_errors.csv'),
'R1.M08':(['墙面蓝实线、激波后红虚线，在四个抛物前缘面板保持一致。'],[] if qa_pass else ['新图等待统一风格/排版终检。'],[],'revision/pointwise_figure_assets.json'),
'R1.M09':(['恢复锥体场并生成有数值色条的壁压图；数值色域来自该场，不猜原截图范围。'],['圆柱温度/抛物前缘扰动图还需匹配原场或相应新长算结果。'],['L02','L04','L05'],'results/pointwise_short/archived_fields_probe.json'),
'R1.M10':(['从原VTS保留六条剖面的所有采样值，温度轴改为圆整刻度。'],[] if qa_pass else ['新图等待统一风格/排版终检。'],[],'inputs/pointwise_sources/hifire_profiles/profiles_metadata.json'),
'R1.M11':(['图13(a)图注已明确包含启动阶段，不再把从t=0起的记录称作晚时历史。'],[],[],'revision/final_text_audit.json')}
if reuse_qa:
    actions['R1.4b']=(['正文给出排序帧序号时间t_m=mΔt_s及共享计数器双递增原因；明确不存在687.01884到666.66667的已确认时间单位转换。输入频率、旧帧和FFT均未修改。'],[],[],'revision/reused_results_manuscript_changes.json')
    actions['R1.4c']=(['补明E-4为45帧、相对时间0至0.0088，最后23帧窗口0.0044至0.0088；不冒称下游已周期化。'],['绝对强迫起点和达到下游周期状态的证据仍未恢复；现有窗口不能自动证明周期化。'],[],'inputs/historical_hifire_series.json')
    actions['R1.9a']=(['重新提取Li原文图3实线，按两幅图各自的主刻度独立标定，先重建各侧压力曲线再相减；撤回粗采样产生的18.42%结果。图9(c)比较真实迎风减背风压差，计算曲线用原共同站位且未滤波。61个共同评价站位MAE=0.0300、RMS=0.0359、范围归一化差异约2.6%；下游微小差别说明读图分辨率限制，不当作实验不确定度。'],[],[],'results/primary_reference_comparisons/analysis.json')
    actions['R1.9b']=(['已补实验原始文献；原压力曲线及0.147%数值参考误差表不变；追加47个既有数值参考点的最大差值及位置。','撤下无参照温度三联图。图4(b)补入Kopriva图8的谱方法归一化壁面热流及8个可辨认实验点，数值热流形状RRE约0.8%，不声称绝对热流误差或实验吻合。','图4(c)只取Zhong图16下半幅，按壁面/出口笔画中心线及驻点轴一次标定（修正旧内边缘标定偏差），提取全部14级可辨线段，补足回折和出口分支，与计算图共用(x−x_n)/R=-0.54至1、y/R=-2.70至0的范围；不逐线移动，近壁混并部分不按计算曲线补画。'],['审稿明确建议的温度剖面或脱体距外部定量标量仍缺独立可核实参考值；新热流比较作为补充，尚不计整条完成。'],[],'results/primary_reference_comparisons/analysis.json')
    actions['R1.M09']=(['锥体壁压图已有真实数值色标；圆柱温度图改用明确标值的等值线对照，两组均使用4.25至7.50、间隔0.25的14级等值线及同一空间范围。'],['图6的181×161×8原始扰动场/原等值线设置尚未匹配；先追溯来源，不按不同网格冒充，也不自动追加全套长算。'],[],'revision/reused_results_manuscript_changes.json')
    actions['R1.8']=(['保留原隐式/GMRES短验收；新增独立输入接口修复及39个原生输入短检查，覆盖33配置/55量；1/4-rank及父版本数值完全一致。','GNU Make 4.4.1干运行解析基准和规范化Makefile通过，未在指定基准复现孤立续行错误。'],['Linux目标环境原生构建仍未验收。','墙钟/总MPI作业内存/每周期成本及小规模扩展性仍待实测；先短基准并随核心算例记录，不默认另起重复长算。'],[],'results/portability_short_02/analysis.json')
    actions['R1.6']=(['共享NS/AD的出口尺度与ALE分支修复及短测已通过。'],['先检查已有场实际出口分支和旧/新目标项；若影响不能忽略，再单列旧目标长对照，复用新目标结果。'],[],'revision/重新定位_必要补算与结果复用.md')
assert set(actions)=={x['ID'] for x in source['items']}
entries=[]
for item in source['items']:
    ident=item['ID'];completed,todo,longs,evidence=actions[ident]
    state='complete' if ident in done else 'awaiting_figure_QA' if ident in plot_items else 'long_compute_hold' if ident in ['R1.1a','R1.2'] else 'partial'
    entries.append(dict(ID=ident,concern=item['审稿关注'],original=item['原文'],state=state,completed=completed,
                        remaining=todo,long_case_ids=longs,evidence=evidence))
counts={k:sum(x['state']==k for x in entries) for k in ['complete','awaiting_figure_QA','partial','long_compute_hold']}
assert sum(counts.values())==31
record=dict(updated=datetime.datetime.now().astimezone().isoformat(timespec='seconds'),total=31,counts=counts,
 color_rule='Red marks completed demands/actions; unfinished demands remain black. Full-item completion is counted only when all demands are addressed.',
 pointwise_paper_final_QA_passed=qa_pass,frequency_policy='Frozen as instructed',extra_cylinder_analysis_in_manuscript=False,
 long_case_pack='Long_Calculation_Cases (preparing)',entries=entries)
pack=R/'Long_Calculation_Cases/Required_20261126/cases_manifest.json'
if not pack.exists():pack=R/'Long_Calculation_Cases/cases_manifest.json'
if pack.exists():
    cp=json.loads(pack.read_text(encoding='utf-8'))
    record['long_case_pack']=str(pack.parent.relative_to(R)).replace('\\','/')
    record['static_case_directories']=cp['case_count']
    record['long_production_runs_launched']=False
    for x in entries:
        x['case_directories']=[c['case_id'] for c in cp['cases'] if x['ID'] in c.get('review_ids',[])]
    record['active_case_links_prefix']=record['long_case_pack']
    record['conditional_items_not_preselected']=['R1.6出口影响长对照','由时间误差触发的dt/2或dt/4','完整收敛成本额外对照']
    outlet=R/'results/operator_taylor/outlet_legacy_control_04/analysis.json'
    if outlet.exists() and json.loads(outlet.read_text(encoding='utf-8'))['status']=='PASS':
        item=next(x for x in entries if x['ID']=='R1.6')
        item['completed'].append('已单列只恢复旧出口目标的控制代码；原函数与重新生成切线的4配置/240项附加短测通过，物理影响仍待长算。')
(D/'reviewer_progress.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
names={'complete':'已完整完成','awaiting_figure_QA':'已改，待图稿终检','partial':'部分完成','long_compute_hold':'待长算'}
def esc(s):return html.escape(s)
parts=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>审稿意见红字进度</title><style>body{max-width:1080px;margin:32px auto;padding:0 18px;font:16px/1.6 "Microsoft YaHei",sans-serif;color:#171717}h1{font-size:26px}.done{color:#c00000}section{border-top:1px solid #ddd;padding-top:12px;margin-top:22px}blockquote{font:15px/1.5 "Times New Roman",serif;white-space:pre-wrap;margin:12px 0;padding:10px 16px;background:#f6f6f6}.status{font-size:14px}table{border-collapse:collapse;width:100%}td,th{border:1px solid #ddd;padding:7px;text-align:left}.note{background:#fafafa;padding:10px}a{color:#185ac8}code{font-size:13px;overflow-wrap:anywhere}</style>']
summary=f'共31条：已完整完成{counts["complete"]}条；已修改、待图稿终检{counts["awaiting_figure_QA"]}条；部分完成{counts["partial"]}条；主要要求待长算{counts["long_compute_hold"]}条。'
parts+=['<h1>审稿意见完成进度（红字版）</h1>',f'<p>{summary}</p>','<p class="note">红字只表示已经落实的具体要求；部分完成不算整条完成。黑字保留未完成内容。频率/旧采样/旧后处理保持冻结。原圆柱0.147%比较保持不变，不采用额外9点实验误差。</p>','<table><tr><th>编号</th><th>审稿关注</th><th>当前状态</th></tr>']
if pack.exists():parts.insert(-1, '<p><a href="../'+record['long_case_pack']+'/README_先读.md">当前补算包：'+str(cp['case_count'])+'个case目录</a>，仅完成静态准备，未启动长算；旧33目录为历史备选，不计为已完成计算。</p>')
for x in entries:parts.append(f'<tr><td><a href="#{x["ID"]}">{x["ID"]}</a></td><td>{esc(x["concern"])}</td><td class="'+('done' if x['state']=='complete' else '')+'">'+names[x['state']]+'</td></tr>')
parts.append('</table>')
for x in entries:
    parts.append(f'<section id="{x["ID"]}"><h2>{x["ID"]}：{esc(x["concern"])}</h2><p class="status">{names[x["state"]]}</p>')
    parts.append('<blockquote class="'+('done' if x['state']=='complete' else '')+'">'+esc(x['original'])+'</blockquote>')
    parts += ['<p class="done">已完成：'+esc(a)+'</p>' for a in x['completed']]
    parts += ['<p>未完成：'+esc(a)+'</p>' for a in x['remaining']]
    parts.append('<p>证据：<code>'+esc(x['evidence'])+'</code></p></section>')
    if x.get('case_directories'):
        parts.insert(-1,'<p>对应补算目录：'+', '.join('<a href="../'+record['long_case_pack']+'/'+n+'/README_中文.md">'+n+'</a>' for n in x['case_directories'])+'</p>')
parts.append('</html>');(D/'审稿意见完成进度_红字版.html').write_text(''.join(parts),encoding='utf-8')
bs=chr(92)
def tex(s):
    mapping={bs:bs+'textbackslash{}','{':bs+'{','}':bs+'}','&':bs+'&','%':bs+'%','$':bs+'$','#':bs+'#','_':bs+'_','^':bs+'textasciicircum{}','~':bs+'textasciitilde{}'}
    mapping['∗']=bs+'ensuremath{'+bs+'ast}'
    mapping['≪']=bs+'ensuremath{'+bs+'ll}'
    return ''.join(mapping.get(c,c) for c in s)
def command(s):return s.replace('@',bs)
t=[command(r'''@documentclass[UTF8,a4paper,10pt]{ctexart}
@usepackage[margin=18mm]{geometry}
@usepackage{fontspec,xcolor,longtable,array,hyperref}
@setmainfont{Times New Roman}
@setCJKmainfont[AutoFakeBold=2]{SimSun}
@setCJKmonofont{SimSun}
@hypersetup{colorlinks=true,linkcolor=blue,urlcolor=blue}
@urlstyle{same}
@setlength{@parindent}{0pt}
@setlength{@parskip}{4pt}
@newcommand{@done}[1]{@textcolor[rgb]{0.75,0,0}{#1}}
@begin{document}
@begin{center}@Large@bfseries 审稿意见完成进度（红字版）@end{center}
''')]
t.append(tex(summary)+bs+'par\n')
if pack.exists():t.append(tex('已另备'+str(cp['case_count'])+'个独立补算case目录，见 Long_Calculation_Cases。仅为静态准备，未启动长算，不计作已完成计算。')+bs+'par\n')
t.append(tex('红字表示已经落实的具体要求；部分完成不计整条完成，未完成要求保留黑色。图稿终检完成后才更新对应整条计数。频率、旧采样、旧后处理保持冻结。圆柱原0.147%比较保持不变，额外9点比较不用于正文。')+bs+'par\n')
t.append(command(r'@begin{longtable}{p{1.25cm}p{10.2cm}p{3.0cm}}编号 & 审稿关注 & 当前状态 @@@hline')+chr(10))
for x in entries:
    cells=[tex(x['ID']),tex(x['concern']),tex(names[x['state']])]
    if x['state']=='complete':cells=[bs+'done{'+cell+'}' for cell in cells]
    line=' & '.join(cells)
    t.append(line+bs*2+chr(10))
t.append(command('@end{longtable}@clearpage')+chr(10))
for x in entries:
    t.append(command('@subsection*{')+tex(x['ID']+'：'+x['concern'])+'}'+chr(10))
    q=tex(x['original']).replace(chr(10),' ')
    if x['state']=='complete':q=bs+'done{'+q+'}'
    elif x['ID']=='R1.1e':
        phrase='i) a Taylor test of the tangent residual and of the tangent shock acceleration'
        q=q.replace(tex(phrase),bs+'done{'+tex(phrase)+'}')
    t.append(command('@begin{quote}@small ')+q+command('@end{quote}')+chr(10))
    for a in x['completed']:t.append(command('@done{已完成：')+tex(a)+'}'+bs+'par\n')
    for a in x['remaining']:t.append('未完成：'+tex(a)+bs+'par\n')
    t.append('证据：'+tex(x['evidence']).replace('/', '/'+bs+'allowbreak ')+bs+'par\n')
t.append(command('@end{document}')+chr(10))
(D/'reviewer_progress.tex').write_text(''.join(t),encoding='utf-8')
print(json.dumps(dict(total=31,counts=counts,final_figure_QA=qa_pass),ensure_ascii=False))
