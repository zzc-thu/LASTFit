from pathlib import Path
import json,csv,re,hashlib
root=Path(__file__).resolve().parents[1]
revision=root/'revision'
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')

history=root/'inputs/historical_hifire_series.json'
data=load(history)
for row in data:
    row['amplitude_author_confirmed']={'E-2':.05,'E-3':.005,'E-4':.0005}[row['case']]
    row['same_setup_except_epsilon_author_confirmed']=True
    row['amplitude_folder_label_only']=None
    row['provenance_note']='Author confirmed same E4 settings with epsilon changed; original independent E2/E3 files were not found in the searched scopes.'
save(history,data)
contract_path=root/'inputs/normalization_contract.json'
contract=load(contract_path)
contract['Fourier_convention']=dict(coefficient='C_n = mean(q_prime exp(-i n omega t))',complex_peak_amplitude='qhat_n = 2 C_n for n>=1; C_0 is mean',reconstruction='q_prime=C_0+Re(sum(qhat_n exp(+i n omega t)))',legacy_HIFiRE_export='2/N sum after subtracting sample mean, evaluated at legacy 666.666666667; not recomputed in this audit.')
contract['HIFiRE_amplitudes_author_confirmed']={'E-2':.05,'E-3':.005,'E-4':.0005}
save(contract_path,contract)

items=load(revision/'review_items.json')
status={
 'R1.1b':'已按dd59确认出口/极轴/生成原函数差异；代码统一与AD再生成待执行',
 'R1.1c':'已核紧凑示例步长/采样；已备同基流诊断输入；论文181×161×8原配置仍未找到',
 'R1.4a':'已统一HIFiRE几何对应L_ref=1m及量纲；历史源版本与绝对时轴仍待核',
 'R1.4b':'已确认dd59强迫f0=687.01883768，旧后处理666.67不是时间换算；重提数据待执行',
 'R1.4c':'已找到三幅值实际存储帧和旧窗口；总时长/绝对时间原点及周期化仍待核',
 'R1.5':'已统一压力/快声波/系数与峰值定义；图5旧数据尺度仍待锁定',
 'R1.6':'已按dd59确认目标压力为1及AD缺失对应出口；修复与影响评估待执行',
 'M06':'已将6026.6明确为参考Re；L_ref=0.1m时单位Re=60266/m；生产网格配置仍缺'
}
for item in items['items']:
    if item['ID'] in status:item['当前状态']=status[item['ID']]
items['code_baseline']='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
items['readiness']='source_audited_inputs_normalized_solver_repairs_and_computations_pending'
save(revision/'review_items.json',items)
with (revision/'审稿意见逐条任务表.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(items['items'][0]));w.writeheader();w.writerows(items['items'])
p=revision/'审稿意见逐条对照.md';text=p.read_text(encoding='utf-8')
for item in items['items']:
    pattern=r'(### '+re.escape(item['ID'])+r'：.*?\*\*当前状态：\*\* )[^\n]*'
    text=re.sub(pattern,lambda m:m[1]+item['当前状态']+'。',text,count=1,flags=re.S)
p.write_text(text,encoding='utf-8')

p=revision/'本轮文本修改说明.md';text=p.read_text(encoding='utf-8')
notice='''
## 后续更新：逐处标红及dd59基准核查

作者要求已进一步落实为逐处标记：保留的词句恢复原色，只有新增/替换文字红色，删除的普通文字显示红色删除线。整块删除的旧公式/结构不在正文强行插入，其完整记录保留在《逐字修订对照.html》。完全新增的小节内容本身均为新增，因此仍标红。

在首轮38组修改之外，已增加8处基于指定提交核查的尺度、频率和傅里叶定义修订，见audited_text_changes.json。主稿已统一抛物面参考Re、HIFiRE的1m长度嵌入、强迫687.01884与后处理666.67的区别，以及数学系数/峰值复振幅的因子2和相位符号。旧数值图表仍未重算。

所有代码审计及未来修复以dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13为唯一基准。389个快照文件通过Git blob核对；当前HEAD没有用作修复来源。完整发现见《出口极轴及生产输入量纲核查.md》，统一输入与来源见inputs/。没有修改求解器或运行CFD。

先前说明中的“量纲全部待核”已由上述逐项核查更新；仍未核实的是原生产源版本、181×161×8抛物面配置、绝对时间原点及图5绘图尺度等，不能把已定义统一约定等同于已复现旧结果。
'''
text=text.replace('所有可显示的新增或替换内容均标红，原文未修改部分保留原色；删除及替换的旧内容完整保存在`text_changes.json`。','所有可显示的新增或替换内容逐处标红，保留词句为原色；普通文字删减以红色删除线显示，完整旧文保存在`text_changes.json`和`逐字修订对照.html`。')
text=text.replace('`redline_audit.json`用原始基线比对去除标记后的稿件，检查新插入的可显示源字符是否均落在红字区域。删除内容不在正文强行显示删除线，按原文保存在JSON，便于逐项核对。','`refine_word_redline.py`在每项修改内按保留/删除/新增词元生成标记；`redline_audit.json`独立检查保留词元来源和生成稿哈希，避免用全局重复词语的不同对齐方式误判。普通删减文字在正文显示红色删除线，整块旧公式/结构在HTML对照中保留。')
text+=notice;p.write_text(text,encoding='utf-8')

p=root/'README.md';text=p.read_text(encoding='utf-8')
text=text.replace('所有可见新增及替换均用红字标注，未修改原文保留原色。','所有可见新增及替换按词句逐处标红，保留词句为原色，普通文字删减显示红色删除线；不再整段统一着色。')
text=text.replace('源文件对照检查确认可见新增字符均受红字标记控制；','变更标记按每项原文/新文的词元比对构造，并核对保留词元来源和稿件哈希；')
text+='''
## dd59基准核查与统一输入

用户明确所有代码修改仅以`dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`为基准。已将389个文件完整提取到`code/LASTFit_dd59ee8e59a3_baseline/`并逐个核对Git blob；该快照保持未修改。实际出口/极轴分支差异、非定常指标路线、配置记录和量纲结论见[核查报告](revision/出口极轴及生产输入量纲核查.md)。本轮没有修改或运行求解器。

- `inputs/normalization_contract.json`：统一参考尺度、压力与声波/Fourier约定。
- `inputs/configuration_inventory.csv`：14份配置的关键设置与推导值。
- `inputs/hifire_same_setup/`：作者确认仅epsilon不同的三幅值历史记录及dd59迁移草案，尚未验证可运行。
- `inputs/paired_parabola_compact/`：共用完整基流的NS/LNS紧凑网格诊断输入，不是论文181×161×8生产配置，尚未运行。
- `inputs/local_and_git_config_search.json`：164份本机CFG及Git历史路径检索记录。
- `revision/逐字修订对照.html`：原文/修订稿的逐处对照，包含删减公式和结构的完整记录。

输入中的`ready_for_production=false`仍有效：出口与切线统一、极轴/GCL、基流收敛和时间/采样验证必须完成后，才能作为生产计算依据。
'''
p.write_text(text,encoding='utf-8')
print(json.dumps(dict(code_baseline=items['code_baseline'],solver_modified=False,author_confirmation_applied=True),ensure_ascii=False))
