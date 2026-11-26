from pathlib import Path
import csv, json, hashlib, re, sys
from collections import Counter

root = Path(__file__).resolve().parents[1]
revision = root/'revision'
changes = json.loads((revision/'text_changes.json').read_text(encoding='utf-8'))
manifest = json.loads((revision/'text_revision_manifest.json').read_text(encoding='utf-8'))
formula = json.loads((revision/'text_formula_checks.json').read_text(encoding='utf-8'))

# Markup is constructed by per-change lexical diffs; verify retained vocabulary
# and the exact generated source, without re-aligning repeated prose globally.
baseline = (root/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf-8-sig')
marked = (root/'cpc_new_CPCstyle_CPC_v4.tex').read_text(encoding='utf-8')
marked = re.sub(r'% Revision convention requested by the author:.*?\\begin\{document\}', lambda m: r'\begin{document}', marked, count=1, flags=re.S)
marked = re.sub(r'^% REVISION_PENDING[^\n]*\n', '', marked, flags=re.M)
baseline=baseline.split(r'\begin{document}',1)[1]
marked=marked.split(r'\begin{document}',1)[1]

clean, mask = [], []
depth = 0
def scan(s, forced=False):
    global depth
    i=0
    while i<len(s):
        if s.startswith(r'\begin{revision}',i):
            depth+=1; i+=len(r'\begin{revision}'); continue
        if s.startswith(r'\end{revision}',i):
            depth-=1; assert depth>=0; i+=len(r'\end{revision}'); continue
        if s.startswith(r'\revdel{',i):
            j=i+8; level=1
            while level:
                if s[j]=='{' and s[j-1]!='\\': level+=1
                elif s[j]=='}' and s[j-1]!='\\': level-=1
                j+=1
            i=j; continue
        if s.startswith(r'\rev{',i):
            j=i+5; level=1; k=j
            while level:
                if s[k]=='{' and (k==0 or s[k-1]!='\\'): level+=1
                if s[k]=='}' and (k==0 or s[k-1]!='\\'): level-=1
                k+=1
            scan(s[j:k-1],True); i=k; continue
        clean.append(s[i]); mask.append(bool(forced or depth)); i+=1
scan(marked)
assert depth==0
plain=''.join(clean)
# Global alignments can select a different occurrence of repeated words than the
# per-change lexical construction. Use an independent vocabulary provenance check.
pattern=r"[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*"
original_tokens=Counter(m[0] for m in re.finditer(pattern,baseline))
retained_tokens=Counter(m[0] for m in re.finditer(pattern,plain) if not any(mask[m.start():m.end()]))
novel_retained={k:n-original_tokens[k] for k,n in retained_tokens.items() if n>original_tokens[k]}
expected_sha=json.loads((revision/'text_revision_manifest.json').read_text(encoding='utf-8'))['revised_tex_sha256']
actual_sha=hashlib.sha256((root/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest()
audit=dict(status='PASS' if not novel_retained and expected_sha==actual_sha else 'FAIL', retained_tokens_without_baseline_provenance=novel_retained, original_baseline_sha256=manifest['baseline_tex_sha256'], tex_sha256=actual_sha, matches_generated_revision_hash=expected_sha==actual_sha, rule='Per-change lexical diff constructs black text from equal original tokens. Independent retained-token multiplicity check plus exact generated-source hash. Deletions retained in source and red-struck in full comparison. This provenance check is not a claim of unique global diff alignment. Non-rendering preamble excluded.')
(revision/'redline_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
assert not novel_retained,novel_retained
assert expected_sha==actual_sha
if '--audit-only' in sys.argv:
    print(json.dumps(dict(status=audit['status'],tex_sha256=actual_sha),ensure_ascii=False))
    raise SystemExit(0)

report='''# v4文本修订记录（红字稿）

日期：2026-11-25。对照基线为v3原LaTeX的只读副本`review/cpc_new_CPCstyle_CPC_v3_baseline.tex`。

## 本轮实际完成

本轮完成38组文字、公式和表头/图注修改。所有可显示的新增或替换内容均标红，原文未修改部分保留原色；删除及替换的旧内容完整保存在`text_changes.json`。主稿入口为`cpc_new_CPCstyle_CPC_v4.tex`。

主要修改包括：三维历史工作和线松弛归属、软件贡献及验证范围；无量纲参考尺度、马赫数、黏性系数单位；快声波压力幅值关系；LF平滑及其切线；迎风/中心差分系数、四阶边界闭合、黏性通量构造；更新量监控定义；AD原函数与生产NS算子的区别；两站位比较与频谱结论的证据边界；网格分布函数g与物理壁面距离h的区分；完整的特征分解和Taylor/幅值验证标准。

附录B的通量Jacobian、左右特征变换在32组可接受状态下通过代数核对，差分系数通过精确分数矩条件检查。它们不是CFD验证，也不证明边界实现、生成切线或全局误差阶正确。

## 尚未完成及不能据此提交的原因

- 未改动求解器，未重新生成AD程序，未启动任何补算，23张原图保持不变；数据表中的旧数值也未重算。
- 原图中更新量仍标作残差范数、部分压力图尺度/色标/刻度问题仍待后处理；图13(a)图注已去掉late-time误称。
- 抛物面6026.6的生产输入定义、HIFiRE参考长度/时间/强迫频率、两分支实际步长和窗口、出口目标压力仍需核实。有关原公式/参数未用推测值替换，源文件有REVISION_PENDING注释。
- 下游站位误差、Taylor余项、三维LNS、网格/时间步/采样收敛、谐波标度和性能都没有新增结果。
- 手稿声明的代码dd59ee8e59a3与本地HEAD 875221c9332a不同。常数、差分模板、Calculate_Flux和监控器已对比这两版本无差异；AD及LNS文件存在其他修改，不能把本地检查当作期刊收到的软件包验证。

因此，这是一份**已做文本修订、等待补充证据的红字工作稿**，不是已完成审稿要求的最终返修稿。下一步按`需要补充计算算例清单.md`执行。

## 逐项改动

| 编号 | 修改说明 | 对应意见 |
|---|---|---|
'''
for c in changes:
    report+=f"| {c['id']} | {c['reason']} | {c['review']} |\n"
report+='''
## 修改标记与复现

LaTeX使用`\\rev{...}`标记局部替换，使用`revision`环境标记段落/公式块。`redline_audit.json`用原始基线比对去除标记后的稿件，检查新插入的可显示源字符是否均落在红字区域。删除内容不在正文强行显示删除线，按原文保存在JSON，便于逐项核对。

`apply_text_revision.py`从不可变基线生成本轮稿件；**后续人工修订后不要直接重跑它**，以免覆盖新修订。`verify_text_formulae.py`仅作代数检查。`document_text_revision.py`生成说明、清单CSV、任务状态及红字源码审计。编译时不得同时修改主tex。
'''
(revision/'本轮文本修改说明.md').write_text(report,encoding='utf-8')

tasks=[
 ('C01','P0','完整耦合算子Taylor测试','U/H/V分别及联合扰动；内点/边界/极轴/驻点','残差及激波加速度余项、斜率、两个原函数差','R1.1b/1d/1e/1f/7'),
 ('C02','P0','三维动网格GCL/自由来流','相容边界，静态/动态网格，至少3级验证','度量/GCL残差、均匀场漂移及细化趋势','R1.2a'),
 ('C03','P1','圆柱稳态网格与外部验证','粗中细3套同族网格','壁压温度、激波位置、脱体距或驻点温度、误差阶','R1.2/9b'),
 ('C04','P1','倾斜钝锥网格验证','3级细化；核对全局/局部网格数','迎背风压力、极轴平滑、激波位置、参考差异','R1.2b/9a'),
 ('C05','P1','抛物前缘时间步独立性','NS和LNS分别减半步长，必要时加第3级','两站位复响应、相位、实际步长/窗口','R1.1a/1c'),
 ('C06','P1','抛物前缘幅值标度与两站位误差','至少3个小幅值；同基流网格强迫窗口','两站位误差及幅相、瞬时差值标度','R1.1a/1e'),
 ('C07','P1','HIFiRE E-4真三维LNS—NS','ε=5e-4，多周向测点，含极区','壁压/H′/V′幅相及三维差异','R1.1g'),
 ('C08','P1','HIFiRE谐波与采样验证','3幅值、统一真实频率、周期窗、充分采样','f0/2f0系数与ε标度、周期性、采样收敛','R1.3/4b/4c'),
 ('C09','P0→P1','出口压力实现及影响','先定量纲，再做隔离和整场影响对照','目标压力、反射/平均场/幅相及切线一致性','R1.6/1b'),
 ('C10','P1','性能与MPI扩展','同物理问题/精度，显隐式/NS-LNS，多规模重复计时','墙钟、总步数、周期代价、峰值内存、环境','R1.8')]
with (revision/'需要补充计算算例清单.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['编号','优先级','任务','建议比较','应交付证据','对应审稿意见','状态'])
    w.writerows([(*x,'未运行；详见同名Markdown清单') for x in tasks])

items=json.loads((revision/'review_items.json').read_text(encoding='utf-8'))
status={
 'R1.1a':'已收紧文字；两站位定量与差异定位待执行',
 'R1.1b':'已区分两种原函数；统一实现/再生成/验证待执行',
 'R1.1c':'已澄清提取定义；生产步长/窗口及时间收敛待补',
 'R1.1d':'已补一致性判据；检验结果尚未完成',
 'R1.1e':'已补Taylor及幅值标度定义；计算待执行',
 'R1.1f':'已由源码确认并补写平滑及非冻结切线；数值检验待补',
 'R1.1g':'已收紧三维验证声称；真三维LNS待补',
 'R1.2':'已区分内点形式阶与全局观测阶；细化待执行',
 'R1.3':'已收紧频谱分类并说明旧值局限；统一提取/补算待执行',
 'R1.4a':'已补一般参考尺度；HIFiRE生产L_ref待核',
 'R1.4b':'已区分强迫频率和峰值频率；实际时间相位待核',
 'R1.4c':'已删除未核实的周期化声称；周期性与时长待补',
 'R1.5':'已修正波幅公式；图中旧数据压力尺度仍待核',
 'R1.7':'已补差分系数/闭合/黏性构造并重写附录B；实现验证待补',
 'R1.8':'已说明LNS用途和迭代/计时区别；构建/性能待补',
 'M01':'文本已修改：补三维前史与隐式方法归属',
 'M02':'文本已统一方程自由来流马赫数符号',
 'M03':'文本已补单位并统一S=110.4 K',
 'M04':'文本已区分H_tot/H及g/h',
 'M05':'已补监控器实际定义；原图符号与生产绘图溯源待同步',
 'M11':'已修改图13(a)图注，注明包含起动段'
}
for item in items['items']:
    if item['ID'] in status:item['当前状态']=status[item['ID']]
items['mode']='text-revision-plus-computation-plan'
items['readiness']='text_revised_computations_pending'
(revision/'review_items.json').write_text(json.dumps(items,ensure_ascii=False,indent=2),encoding='utf-8')
with (revision/'审稿意见逐条任务表.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(items['items'][0]));w.writeheader();w.writerows(items['items'])

# Keep the original English review text, while synchronizing its status fields.
mapping_path=revision/'审稿意见逐条对照.md'
mapping=mapping_path.read_text(encoding='utf-8')
mapping=re.sub(r'共有20个主要行动项、11个次要行动项[^\n]*', '共有20个主要行动项、11个次要行动项。已完成首轮文本修订；各项状态如下，并与CSV任务表同步。计算、代码修复和原图片后处理仍待完成，本轮不生成声称全部完成的英文回复信。',mapping,count=1)
for item in items['items']:
    pat=r'(### '+re.escape(item['ID'])+r'：.*?\*\*当前状态：\*\* )[^\n]*'
    mapping,n=re.subn(pat,lambda m:m[1]+item['当前状态']+'。',mapping,count=1,flags=re.S)
    assert n==1,item['ID']
mapping=mapping.replace('- 尚未启动补算、改写正文结论或修复代码；所有性能、斜率和误差改善均待真实验证。','- 已完成首轮红字文本修订并收紧结论；尚未启动补算或修复代码，所有新性能、斜率和误差改善仍待真实验证。')
mapping_path.write_text(mapping,encoding='utf-8')
plan_path=revision/'中文返修步骤.md'
plan=plan_path.read_text(encoding='utf-8')
plan=plan.replace('**本轮属于“返修任务整理”，不是已完成的逐点回复。** 后文“补充”“修正”“提供”均表示待执行任务。当前没有新增验证结果、性能数字或已通过的测试。','**本文件保留返修总体计划，当前已完成首轮红字文本修订，尚未完成全部审稿要求。** 最新状态见逐条任务表，具体文本变更见《本轮文本修改说明》，计算安排见《需要补充计算算例清单》。没有新增CFD验证结果或性能数字；代数核对不等同于求解器验证。')
plan=plan.replace('本轮已完成工作区建立：复制主稿、23张图片、v3对照PDF、LaTeX包和审稿报告，并保存文件校验。v4主稿目前与v3相同，没有实施正文修正。','已建立工作区并保留v3基线：复制主稿、23张图片、v3对照PDF、LaTeX包和审稿报告，保存文件校验。此后已完成38组红字文本与公式修订；原图和数值结果未重算。')
plan=plan.replace('当前整体状态：`needs_author_input`，同时可以直接从版本冻结、构建语法与算子静态核查着手；这里的状态表示返修证据尚未齐全，不表示本次中文计划未完成。','当前整体状态：`text_revised_computations_pending`。首轮红字工作稿已编译；仍须完成输入溯源、代码核查、补算和图表后处理，不能视作最终返修稿。')
plan_path.write_text(plan,encoding='utf-8')

ledger='''# 本轮术语与尺度约定

| 符号 | 含义 | 与其他符号的区别 |
|---|---|---|
| M∞ | 自由来流马赫数 | 统一EOS/导热系数中的Ma；不将局部速度自动当成自由来流Mach |
| Re | 以L_ref定义的参考雷诺数 | 有量纲单位雷诺数为Re/L_ref，抛物面6026.6来源仍待核 |
| H、V、a_s | 网格线方向的激波高度、速度、加速度 | H_tot为总焓 |
| g(η) | 壁面到激波的无量纲网格分布函数 | h保留为壁面物理距离 |
| Uξ=wξ+ξ_t | 动坐标逆变速度 | wξ=v·∇ξ是静止空间收缩速度 |
| δ=0.05 | LF平方根平滑常数 | 并非扰动幅值ε，也非Taylor步长a |
| D_m | 接受的保守量更新的MPI局部均值平均 | 不是PDE右端L2范数，也没有除初值 |
| F_NS / F_AD / L_AD | 生产NS原函数、AD原函数、其切线 | 不预设两个原函数完全相同 |
| f₀ | 由施加强迫的相位定义的频率 | 与有限窗FFT峰值bin频率不同 |

压力采用ρ∞U∞²尺度，因此p∞=1/(γM∞²)，快声波|p′|=ε/M∞，相对压力|p′|/p∞=γM∞ε。旧图是否采用同尺度仍需追溯原始后处理。
'''
(revision/'术语与尺度约定.md').write_text(ledger,encoding='utf-8')
print(json.dumps({'redline_audit':audit['status'],'change_groups':len(changes),'core_computation_tasks':len(tasks),'tracker_items':len(items['items'])},ensure_ascii=False))
