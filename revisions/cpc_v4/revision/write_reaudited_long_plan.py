from pathlib import Path
import json, hashlib, shutil, csv
from datetime import datetime

R = Path(__file__).resolve().parents[1]
P = R / 'Long_Calculation_Cases'
D = R / 'revision'
stamp = datetime.now().astimezone().isoformat(timespec='seconds')
hist = D / 'history/pre_long_scope_reaudit_20261126'
hist.mkdir(parents=True, exist_ok=True)
for p in [P/'README_补算顺序.md', P/'cases_manifest.json', R/'README.md', D/'长时间计算任务清单.md', D/'review_items.json', D/'审稿意见逐条对照.md']:
    dst = hist/p.name
    if p.exists() and not dst.exists():
        shutil.copy2(p,dst)

report = '''# 长算范围重新定位：先复用结果，再补缺口

核查日期：2026-11-26。唯一代码基准仍为 dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13；历史频率、旧帧及FFT不改。本次只检索、读回和后处理，没有启动长时间生产计算。

## 结论

旧包的33个目录是展开的备选配置，不是33个必算任务。撤回原来“圆柱、钝锥各做三网格，再把抛物前缘和HIFiRE各做全套三步长”的默认安排。

当前明确缺少的是 **三类核心结果**：一组空间网格收敛；一套同基流/同网格的NS—LNS及三幅值比较；一组真实三维NS—LNS比较。出口影响必须评估，但先做分支与现有场的短诊断，再决定是否需要独立长对照。具体网格、步长和总时长须通过共同基流及短先导后冻结，不采用旧目录里的规模作为默认要求。

## 1. 已定位到的结果及复用边界

| 已有数据 | 本次核查发现 | 可以省掉什么 | 仍不能替代什么 |
|---|---|---|---|
| `I:\\Result\\Un_Hifire_fine\\E-2`、`E-3`、`E-4` | 分别有49、123、45帧历史NS场，并有幅值/模态分析文件；E-2/E-3配置溯源仍需核实，不能只按文件夹名认定全部参数 | 为重画现有HIFiRE云图、曲线或整理已有幅值趋势而重跑这三组 | 修复后算子的同网格NS/LNS一致性；已确认来源的输入幅值和绝对时间起点 |
| `I:\\Result\\Un_Hifire_fine\\RESU` | 有160×151×160物理网格的存档场，前阶段已提取剖面 | 仅为补已有HIFiRE剖面而重算 | 在当前修复算子下已收敛的共同基流证明 |
| 锁定基准 `example/circular_cylinder/restart` | 101×61×20，8分区，完整Q/坐标；已提取驻点温度剖面及激波脱体距离，Δ/R≈0.4854663 | 仅为圆柱温度色标、驻点温度或脱体距离重新求流场 | 三网格收敛；修复后当前算子的稳态验收。原压力图/0.147%数值参考比较保持不变 |
| 锁定基准 `example/parabolic_lns/restart` | 有81×51×8完整重启，可作为共同续算初值 | 从解析/冷态重新生成紧凑抛物前缘初场 | 当前修复算子的已收敛基流；配套完整时序 |
| `F:\\3D_SF` 的多个 `LNSResults` 及 `I:\\Result\\SF_3D_singular_10deg\\SF_3D` | 已检查的旧LNS主文件为81×101×8、只有两帧；同目录NS时序为81×51×8。目录名不能证明真实三维NS/LNS成对验证 | 不再把“本机没有任何LNS结果”当作起算理由；旧文件可追溯/辅助定位 | 同网格、同基流、同窗口的成对响应，以及真实三维算例 |
| 锁定基准 `example/blunt_cone_aoa1/restart`，`I:\\Result\\Hifire5b\\RESU` / `RESU_new` | 有三维基流候选重启；Hifire5b的LNSResults目录为空；锥体旧重启激波速度约1.10e-2 | 可以先评估旧场作为续算初值，避免默认冷起算 | 当前已收敛三维共同基流和三维LNS响应 |
| `F:\\其他\\vadition case` 的圆柱、圆锥及抛物前缘数据 | 有已用于论文的参考/本方法压力曲线、锥体原始场与图件 | 重复计算已有压力表、已可重画的线图 | 不同网格的独立收敛证据 |
| `I:\\Result\\UNSF_para_pert` | 已找到的场为181×241×8，不是原文所述181×161×8 | 可保留作来源追查，优先找原场/原等值线设定 | 不把不匹配的网格直接冒充图6原场；缺色标本身不自动触发全套长算 |

### 旧基流为什么只先当初值

本次对圆柱做原生零步读回：物理域Q、残差、Jacobian和激波加速度均有限，但修复后算子的归一化密度RHS约1.165，激波加速度约2.26e-2。紧凑抛物前缘旧场对应约288.19及0.2499。旧文件中的激波速度很小，并不证明它们满足当前修复算子的稳态方程。因此可以复用来续算，不能直接跳过残差验收。

圆柱旧文件另有58560个未使用外层ghost Q非有限值；物理域读回与RHS检查通过。这一诊断范围已单独记录，不据此将物理域数据判为损坏。驻点温度/脱体距离是存档数据的描述量，不是新收敛解，也没有新增相对实验误差。

## 2. 真正保留的核心补算

| 核心结果 | 审稿依据 | 最小安排 | 复用与停止扩展规则 |
|---|---|---|---|
| A：一组三网格稳态收敛 | R1.2明确要求至少一个算例 | 选一个几何，三层有系统关系的网格；统一物理条件/修复代码，比较壁面量、激波位置并控制迭代误差 | 优先与B的抛物前缘共同基流合并；若选圆柱更可靠，则只做圆柱这一组。不同时默认做圆柱、钝锥两套。尚未找到可直接验收的同配置三层旧结果 |
| B：抛物前缘同条件NS—LNS及幅值标度 | R1.1a、R1.1c、R1.1e | 一份验收共同基流；NS至少三个幅值；LNS一个参考幅值、其余按线性关系缩放；同网格、强迫、采样时刻和分析窗口，报告两个站位及差异标度 | 一套时序同时支持两站位、三幅值、误差来源和每周期成本。共用基流，不为每个幅值重算基流。不把旧81×101 LNS和81×51 NS硬配成一组 |
| C：一组真实三维NS—LNS响应 | R1.1g要求至少一个三维例，HIFiRE只是建议例 | 优先核验现有HIFiRE或有攻角钝锥基流，再选择一组能体现三维耦合的网格、一个幅值，进行NS/LNS成对响应 | 不默认192 rank、160×151×160大网格和三档步长；不为此再做E-2/E-3。旧E-4可作历史参考，未经版本/网格/基流/窗口核验不能直接与新LNS当作一致性对照 |

三幅值比较对应的是实际非线性与LNS差异随ε的变化；Taylor测试已做，但不能代替这组有限时间响应。三维短测/极轴Taylor也不能代替C的实际流动响应。具体作业数不在本轮虚定：A与B可以合并基流，C可从已有三维场续算，能省几次需由验收结果确定。

## 3. 先检查再决定是否长算

| 项目 | 先做什么 | 追加长算的触发条件 |
|---|---|---|
| 出口旧/新目标压力影响（R1.6） | 对选定已有场检查亚声速出口分支、目标项和旧/新目标的残差变化；只改变目标压力，保留其余修复一致 | 若相关流动/时间段确实触发且影响不能忽略，增加一组旧目标对照，复用核心任务的新目标结果。不能仅凭单帧零步检查宣称影响可忽略；不预设必须另跑钝锥中网格 |
| dt/2、dt/4 | 先溯源历史步长/窗口，冻结成对运行的相同步长，并做短时间误差检查 | 只有时间误差会影响NS—LNS/幅值结论时才加长时间dt/2；dt/4进一步按结果决定。不预设抛物前缘和HIFiRE各六条全时程 |
| 更大HIFiRE网格/额外三维幅值 | 核心三维算例的空间分辨率、信号到达和时间窗检查 | 基本三维比较无法支持结论时再追加；不能把短瞬态尚未到达观测位置当作完成 |
| 显式/隐式完整收敛成本比较 | 先查原日志能否恢复墙钟、残差阈值和机器信息；在核心计算记录这些量 | 如保留明确整体加速结论而旧日志不足，才补同容差完整比较。DPLUR不是默认必算项 |

## 4. 从独立长算清单撤下、但仍要完成的工作

- HIFiRE E-2/E-3/E-4现有图和幅值趋势：先利用已有数据并标明配置溯源边界；旧频率和FFT保持冻结。
- 圆柱驻点温度/脱体距离和温度色标：已有原始场并已提取数据，无需专门再求解；后续完成图稿QA与正文逐字红字同步。提取结果见 `results/available_restart_audit/`，不冒称已纳入当前发布PDF。
- 图6原等值线：继续追查匹配原场或原绘图设定；这是数据来源/绘图问题，暂不新增全流场长算。
- MPI小规模扩展性、内存、单步成本：优化构建后做固定工作量短基准；NS/LNS每物理周期成本从核心任务B/C记录，避免另起重复响应长算。需要的性能证据仍保留，不能用检查构建/Od结果代替。
- Linux目标环境原生构建验证：平台/编译任务，不属于流动长算；Windows和GNU make干运行检查不能冒充Linux原生验证。
- 已通过的共享原函数/AD、出口/极轴、GCL、Taylor与时间推进短测，不为增加case数量而重复生产求解。

## 5. 执行约束与当前状态

1. 保留33个旧目录作为备选准备材料，不删除源文件；本报告及 `execution_scope_reaudit.json` 优先于旧顺序和每case旧说明。
2. 所有旧目录均未被本轮选定启动。已有181×161×8、固定8周期和极细候选dt不是审稿最低要求，先撤出默认运行安排；重新选择后成对更新输入、依赖、哈希和验收门槛，不能直接批量跑旧包。
3. 论文完成项仍按实际文稿/图稿验收计数，本次缩减计划不增加“已完成”项；31条审稿英文原文不改。
4. 检索覆盖本次列出的I盘结果、F盘3D_SF、本地LASTFit及锁定基准example；没有声称已搜索本机每一块磁盘或确认全部原生产配置。

证据文件：`results/remaining_archive_probe/`（目录、几何、配置及F3D主文件extent核查）；`results/available_restart_audit/restart_inventory_and_shape_checks.json`；`results/existing_cylinder_native_probe_owned_02/probe_metrics.csv`；`results/long_case_pack_short_checks/compact_restart_np1/probe_metrics.csv`；`inputs/historical_hifire_series.json`。后处理原始文件只读，输出仅位于cpc_v4。
'''
target = D/'重新定位_必要补算与结果复用.md'
target.write_text(report, encoding='utf-8')

m = json.loads((P/'cases_manifest.json').read_text(encoding='utf-8'))
decisions=[]
for c in m['cases']:
    cid=c['case_id']
    if cid.startswith('L02_'):
        category='alternative_grid_family'; reason='A的一种候选；不与钝锥三网格同时默认执行'
    elif cid.startswith('L03_'):
        category='alternative_or_3D_baseflow'; reason='三网格非默认必算；一个基流可能复用于C，先核验旧重启'
    elif cid.startswith('L01_'):
        category='conditional_full_cost_comparison'; reason='先恢复已有计时；DPLUR非默认必算'
    elif cid.startswith('L04_'):
        category='core_redesign_with_reuse'; reason='B的共同基流；复用81×51×8旧场续算，并考虑与A合并；旧181×161设计非默认'
    elif cid.startswith(('L05_','L07_')) and ('dt2' in cid or 'dt4' in cid):
        category='conditional_time_refinement'; reason='仅在时间误差影响结论时追加，非默认全时程'
    elif cid.startswith('L05_'):
        category='core_redesign_with_reuse'; reason='B的成对响应；先冻结共同基流、网格、窗口和经检查的dt'
    elif cid.startswith('L06_'):
        category='core_redesign_with_reuse'; reason='B的额外NS幅值；共用一次LNS并线性缩放，不重复基流'
    elif cid.startswith('L07_') and ('E2' in cid or 'E3' in cid):
        category='existing_data_first'; reason='本机已有E-2/E-3历史NS结果；不为重画现有图重新运行'
    elif cid.startswith('L07_'):
        category='core_3D_geometry_and_grid_reselection'; reason='C只需一组真实三维成对响应；优先旧场续算，旧全尺寸设计非默认'
    elif cid.startswith('L08_'):
        category='short_diagnosis_then_conditional_control'; reason='R1.6仍须评估；先短查实际分支，再定几何及是否长对照'
    elif cid.startswith(('L09_','L10_')):
        category='short_benchmark_or_core_run_measurement'; reason='性能证据保留；固定工作量短测及B/C实测，不另起重复长响应'
    else:
        raise AssertionError(cid)
    decisions.append(dict(case_id=cid,category=category,reason=reason,selected_for_launch=False,old_config_requires_scope_review=True))
assert len(decisions)==33
scope=dict(updated=stamp,mode='triage_only_reuse_before_new_runs',code_baseline=m['baseline'],
           report='revision/重新定位_必要补算与结果复用.md',
           static_prepared_directory_count=33,mandatory_directory_count=None,
           core_evidence_groups=['A_one_grid_family','B_matched_NS_LNS_three_amplitudes','C_one_real_3D_pair'],
           conditional_assessments=['outlet_effect','temporal_error','full_steady_cost_if_claimed'],
           production_runs_launched=False,old_frequency_and_FFT_changed=False,
           reviewer_completion_count_changed=False,cases=decisions)
(P/'execution_scope_reaudit.json').write_text(json.dumps(scope,ensure_ascii=False,indent=2),encoding='utf-8')
with (P/'补算范围复核索引.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(decisions[0]));writer.writeheader();writer.writerows(decisions)
m['execution_scope_reaudit']='execution_scope_reaudit.json'
m['prepared_directories_are_not_mandatory_queue']=True
m['scope_reaudit_date']=stamp
(P/'cases_manifest.json').write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf-8')

(P/'README_补算顺序.md').write_text('''# 补算范围已重新核对（2026-11-26）

**原33个目录是备选配置，不能逐目录默认执行。旧的大网格、三档步长和圆柱/圆锥两套网格家族已撤出默认安排。** 本轮没有启动长算。

以[重新定位报告](../revision/重新定位_必要补算与结果复用.md)、[逐case复核索引](补算范围复核索引.csv)和[机器可读范围](execution_scope_reaudit.json)为准。原顺序存于 `../revision/history/pre_long_scope_reaudit_20261126/README_补算顺序.md`，各case原有输入/代码保留。

当前三类核心缺口：

1. 一组三网格收敛，优先与抛物前缘共同基流合并；圆柱、钝锥不默认各算三层。
2. 同网格、同基流、同窗口NS/LNS与至少三幅值比较；三个NS幅值共用一份线性响应，补齐两个站位。
3. 一组真实三维NS/LNS；先利用现有三维场续算，不默认全尺寸HIFiRE及E-2/E-3重跑。

出口影响先短查实际分支后定长对照；时间步细化按误差证据触发。性能仍需记录，但采用短基准及核心算例实测，避免重复长算。

先重新选定网格、步长与窗口，再成对更新独立case、依赖与哈希。现有目录的“已准备”仅为静态状态，不等于选定、收敛或生产验收。
''',encoding='utf-8')
(D/'长时间计算任务清单.md').write_text('''# 当前长时间计算任务清单

2026-11-26已按本机已有数据和审稿原文重新缩减。**请以[重新定位_必要补算与结果复用.md](重新定位_必要补算与结果复用.md)为准。**

原10组/33目录的展开计划保存在 `history/pre_long_scope_reaudit_20261126/长时间计算任务清单.md`。这些目录是备选材料，不能作为必跑数量。当前保留三类核心结果及按短诊断决定的出口对照；没有启动长算。
''',encoding='utf-8')

readme=(R/'README.md').read_text(encoding='utf-8')
start=readme.index('## 一 case 一目录的补算包')
end=readme.index('## 代码与验证边界',start)
readme=readme[:start]+'''## 补算范围已重新缩减

2026-11-26核对本机数据后，以[必要补算与结果复用报告](revision/重新定位_必要补算与结果复用.md)和[逐case范围索引](Long_Calculation_Cases/补算范围复核索引.csv)为准。原33个目录是备选材料，不能视为33项必算，也不再默认执行圆柱/钝锥各三网格、全尺寸HIFiRE和两几何三档时间步。

保留三类核心结果：一组网格收敛、同条件NS/LNS与三幅值、一个真实三维NS/LNS对照。出口影响先短查后定长对照。HIFiRE E-2/E-3/E-4历史NS场、圆柱温度/脱体距离原场及多个旧重启已定位；旧场需在修复后算子下验收才能作为已收敛基流。性能采用短基准及核心任务实测。

本轮仅重新核查范围与数据，没有启动长算。原目录及旧计划保留；待选定规模后更新输入、依赖和哈希。新提取的圆柱温度诊断尚未纳入本页顶部已发布PDF；本次范围缩减不改变论文完成项计数。历史输入频率、旧帧、旧FFT冻结。

'''+readme[end:]
(R/'README.md').write_text(readme,encoding='utf-8')

book=D/'review_items.json'
data=json.loads(book.read_text(encoding='utf-8'))
quotes=lambda o: hashlib.sha256(json.dumps({x['ID']:x['原文'] for x in o['items']},ensure_ascii=False,sort_keys=True).encode()).hexdigest()
before=quotes(data)
assert before=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
data['long_run_scope_reaudit']='revision/重新定位_必要补算与结果复用.md'
data['long_case_directory_fields_are_legacy_candidates']=True
data['scope_reaudit_does_not_change_completion_counts']=True
assert quotes(data)==before
book.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
md=D/'审稿意见逐条对照.md'
s=md.read_text(encoding='utf-8')
notice='> 2026-11-26范围复核：下列补算目录为旧备选映射，不是必跑清单；实际以[必要补算与结果复用报告](重新定位_必要补算与结果复用.md)为准。本次计划缩减不改变完成项计数。\n\n'
if notice not in s:
    first=s.index('\n')+1;s=s[:first]+'\n'+notice+s[first:];md.write_text(s,encoding='utf-8')

evidence=[out for out in sorted((R/'results/remaining_archive_probe').glob('*.json'))]
evidence += [R/'results/available_restart_audit/restart_inventory_and_shape_checks.json',R/'results/available_restart_audit/cylinder_temperature_diagnostics.json',R/'results/existing_cylinder_native_probe_owned_02/probe_metrics.csv',R/'inputs/historical_hifire_series.json']
checks=dict(status='PASS',updated=stamp,case_decisions=len(decisions),all_old_cases_accounted_for=True,
            selected_for_launch=sum(x['selected_for_launch'] for x in decisions),production_runs_launched=False,
            preserved_reviewer_quote_sha256=before,report_exists=target.exists(),
            evidence_sha256={p.relative_to(R).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in evidence})
(D/'long_scope_reaudit_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in checks.items() if k!='evidence_sha256'},ensure_ascii=False,indent=2))
