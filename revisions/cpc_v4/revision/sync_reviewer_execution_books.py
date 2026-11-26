from pathlib import Path
import json,csv,hashlib,shutil,html
R=Path(__file__).resolve().parents[1];D=R/'revision'
# Keep the current scope audit when regenerating progress books: prepared
# directories are legacy alternatives, not an automatically selected run queue.
scope_audit=R/'Long_Calculation_Cases/execution_scope_reaudit.json'
scope_section=None
if scope_audit.exists() and (R/'README.md').exists():
    old_readme=(R/'README.md').read_text(encoding='utf-8')
    if '## 补算范围已重新缩减' in old_readme:
        scope_section=old_readme[old_readme.index('## 补算范围已重新缩减'):old_readme.index('## 代码与验证边界')]
progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf-8'))
assert progress['counts']['complete']==18 and progress['static_case_directories']==33
book=D/'review_items.json';src=json.loads(book.read_text(encoding='utf-8'))
quotes=lambda o:hashlib.sha256(json.dumps({x['ID']:x['原文'] for x in o['items']},ensure_ascii=False,sort_keys=True).encode()).hexdigest()
assert quotes(src)=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
backup=D/'history/pre_long_case_pack';backup.mkdir(parents=True,exist_ok=True)
for p in [book,D/'审稿意见逐条任务表.csv',D/'审稿意见逐条对照.md',R/'README.md']:
    dst=backup/p.name
    if not dst.exists():shutil.copy2(p,dst)
lookup={x['ID']:x for x in progress['entries']}
labels={'complete':'已完整完成','partial':'部分完成','long_compute_hold':'待主要长算','awaiting_figure_QA':'待图稿终检'}
for item in src['items']:
    x=lookup[item['ID']]
    item['当前状态']=labels[x['state']]+'。'+'；'.join('已完成：'+a for a in x['completed'])+'；'+'；'.join('未完成：'+a for a in x['remaining'])
    item['已完成证据']=x['evidence']
    item['对应补算case']='; '.join(x.get('case_directories',[]))
src.update(mode='pointwise_text_figures_and_static_case_pack_verified',readiness='revision_working_draft_long_runs_and_other_unresolved_items_pending',
           progress_counts=progress['counts'],long_case_directories=33,long_production_runs_launched=False,
           current_PDF='output/pdf/manuscript_v4_pointwise_revision.pdf')
assert quotes(src)=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
book.write_text(json.dumps(src,ensure_ascii=False,indent=2),encoding='utf-8')
keys=list(dict.fromkeys(k for x in src['items'] for k in x))
with (D/'审稿意见逐条任务表.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(src['items'])
lines=['# 审稿意见逐条执行对照','',
 '当前31项：完整完成18项，部分完成11项，主要待长算2项。新增33个case目录只是静态准备，不计作已完成计算。',
 '以[红字进度表](审稿意见完成进度_红字版.html)、[最新红字论文](../output/pdf/manuscript_v4_pointwise_revision.pdf)和[补算顺序](../Long_Calculation_Cases/README_补算顺序.md)为当前入口。',
 '英文原意见保持不变；下列编号和所提图/式号沿用原审稿报告，不冒称为修订稿最终行号。频率/旧采样/FFT冻结。','']
for x in progress['entries']:
    lines+=['## '+x['ID']+'：'+x['concern'],'', '状态：'+labels[x['state']],'']
    lines+=['> '+line for line in x['original'].splitlines()]+['']
    lines+=['<span style="color:#c00000">已完成：'+html.escape(a)+'</span>\n' for a in x['completed']]
    lines+=['未完成：'+a+'\n' for a in x['remaining']]
    lines+=['证据：`'+x['evidence']+'`','']
    if x.get('case_directories'):lines+=['补算目录：'+', '.join('`'+n+'`' for n in x['case_directories']),'']
if scope_audit.exists():
    lines[2:2]=['> 补算范围已重新核对：下列目录为旧备选映射，不是必跑清单；以[必要补算与结果复用报告](重新定位_必要补算与结果复用.md)为准。完成项计数不因计划缩减而增加。','']
(D/'审稿意见逐条对照.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
readme='''# CPC v4 返修工作区

当前入口：[43页红字论文](output/pdf/manuscript_v4_pointwise_revision.pdf)、[匹配LaTeX源包](output/LASTFit_CPC_v4_Pointwise_LaTeX_Source.zip)、[逐字修订对照](revision/逐字修订对照.html)。新增/替换词句标红，原文保留黑色；删除内容在对照HTML中用红色删除线记录。

审稿31项：**完整完成18项、部分完成11项、主要待长算2项**。详见[红字进度表](revision/审稿意见完成进度_红字版.html)和[逐条执行表](revision/审稿意见逐条任务表.csv)。这是返修工作稿，不能当作全部问题已解决的最终修回稿。

## 一 case 一目录的补算包

[Long_Calculation_Cases/README_补算顺序.md](Long_Calculation_Cases/README_补算顺序.md)列出33个独立目录，其中7个为可选对照/精化。每个目录包含输入、原配置、源代码、Windows检查版程序、零步/RHS检查器、运行与基流传递脚本、参考数据、绘图风格、校验文件及验收说明。本轮没有启动长时间生产计算，也没有把旧重启当作已验收基流填进去。

先完成父case基流及其真实RHS/激波量/迭代误差验收，再准备子case；未验收时脚本会阻止运行。HIFiRE目标大网格的几何/资源、性能优化构建、Linux目标编译器/MPI验证等前置条件逐项注明，静态准备不等于已具备所有平台的运行验收。

新抛物前缘181×161×8网格已做单rank零步检查，候选新时间步按测得的初始CFL界细化；共同输出物理时刻保持一致，待收敛基流后复核。历史输入频率、旧帧、旧FFT与已有时间历史冻结。

## 代码与验证边界

- 唯一基准：`dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`，未修改快照及389文件锁定在`code/`。
- 默认修复代码仍为`code/LASTFit_implicit_repair`，已完成共享NS/AD、出口/极轴、GCL、隐式动作和时间推进短验收；没有声称已取得新的收敛生产流场。
- `code/LASTFit_outlet_control`仅为L08控制实验：相对默认生产源文件只改变旧目标压力及其自动生成切线，附加4配置/240项短测通过；不作为默认求解器。
- 本轮新增5个原生零步/重启读回检查，新181×161×8网格另做1次零步；均不推进生产时间，不证明真实流动长时稳定或收敛。
- Windows检查构建不用于性能结论。各case的Linux兼容性准备脚本只作用于独立构建副本；Linux原生编译/运行尚未完成验收。

本轮仅重处理有来源的曲线、锥体压力场及HIFiRE剖面；原圆柱压力图、原误差表和0.147%数值参考比较保持原样。修改后的线图统一使用Times New Roman、变量斜体及相同的最终印刷字号/线宽。

原审稿报告在`review/review_original.pdf`；历史阶段交付保留在`output/`与`revision/history/`，当前以本页顶部的PDF、源包和红字进度表为准。
'''
if scope_section:
    begin=readme.index('## 一 case 一目录的补算包')
    end=readme.index('## 代码与验证边界',begin)
    readme=readme[:begin]+scope_section+readme[end:]
(R/'README.md').write_text(readme,encoding='utf-8')
print('Execution books synchronized; original 31 reviewer quotations unchanged.')
