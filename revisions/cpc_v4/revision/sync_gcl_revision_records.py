from pathlib import Path
import hashlib,json,csv
R=Path(__file__).resolve().parents[1]
p=R/'revision/需要补充计算算例清单.md'
old=p.read_text(encoding='utf-8')
head='''# CPC返修：当前补算清单

日期：2026-11-25。唯一基准为`dd59ee8e59a3`，修复源代码为`code/LASTFit_gcl_repair`。本清单反映最新验收状态；首轮计划原文已保存在`revision/history/pre_gcl_paper/需要补充计算算例清单.md`。

主稿已同步GCL、共享算子和原生验证证据，见[本轮论文修订说明](论文同步修订说明_GCL.md)。原物理算例与23张原图没有用修复版重算，不能据本轮算子验收宣称最终返修完成。

| 编号 | 当前状态 | 接下来仍需完成 |
|---|---|---|
| C01 完整离散算子Taylor | 已通过13配置、520扰动、780方向／区域检查；共享NS/LNS实际入口已检查 | 生产问题中的幅值／时间独立性另按C05—C07执行 |
| C02 GCL／自由来流／几何 | 已通过25曲线、2直角、4一阶及4时间步入口；正文新增验证表和附录 | 真正物理生产网格、粘性解的空间／时间收敛仍需补算 |
| C03 圆柱空间细化 | 待完成 | 修复版同族三网格，真实RHS及激波收敛、壁压／脱体距／驻点量 |
| C04 倾斜钝锥空间细化 | 待完成 | 同族三网格，确认全局／局部网格含义，迎背风壁压和近极区误差 |
| C05 抛物面时间步独立性 | 待完成 | 同基流／网格／物理时间窗的NS RK4与LNS AB4步长减半 |
| C06 抛物面幅值标度 | 待完成 | 至少三幅值、两站位温度复响应及瞬时误差标度；补齐第二站位 |
| C07 真三维LNS—NS | 待完成 | E-4修复版、三维非轴对称基流、长短轴及非主轴壁压和H′/V′ |
| C08／P05 频率和后处理 | 按作者指示冻结 | 当前不改频率、采样、后处理或旧图；仅保留已写入正文的采样解释 |
| C09 出口影响 | 目标尺度、特征归一化、ALE分支及原生一致性已修复检查 | 出口反射、基流／激波位置和壁压幅相敏感性生产计算 |
| C10 性能／并行 | 待完成 | 修复版优化构建，同精度／同收敛目标、重复计时、核数扩展和内存 |
| C11 隐式路线适配 | 已定位旧解析几何／近似矩阵路径，未验收 | 独立副本适配DPLUR／MF-GMRES／多重网格，真实残差下降和MPI一致性；通过后再作隐式生产计算 |

建议顺序：C11隐式路线审计与必要适配，或选用已验收共享显式路径；冻结生产版本和输入后完成C03/C04、C05、C06/C07及C09，最后C10。C08/P05继续冻结，不因旧计划中的建议而自行启动。

## 具体设计（保留首轮方法建议，执行状态以上表为准）

以下是最初的验收设计，不是当前状态记录。涉及C01/C02及C09算子修复的“先做／未做”表述均为历史计划；最新结果以[重新验收报告](GCL自由来流修复与重新验收报告.md)为准。涉及C08/P05的后处理重算建议暂不执行。

'''
tail=old[old.index('## 各项具体怎么做'):]
# Remove obsolete broad state claims at the end of the inherited plan.
tail=tail.replace('当前尚未启动上述计算，也没有预填成功结果。','C01/C02及C09算子检查已完成；其余执行状态以上方最新清单为准。')
p.write_text(head+tail,encoding='utf-8')
term=R/'revision/术语与尺度约定.md'
s=term.read_text(encoding='utf-8')
s=s.replace('| F_NS / F_AD / L_AD | 生产NS原函数、AD原函数、其切线 | 不预设两个原函数完全相同 |','| F_NS / F_AD / L_AD | 生产NS入口、共享原函数、其切线 | 修复版生产入口调用共享原函数；独立参考F_ref仅另做基态对照 |')
if '| 𝒱、B、A_j |' not in s:
    s+='\n| 𝒱、B、A_j | 离散映射体积、时间余因子、空间余因子 | 𝒱=1/J，与激波速度V不同；保守势定义见论文新增附录 |\n| α_ξ、p_g | 空间常量光滑LF上界、全域范数指数 | 每阶段随状态／几何重算，切线包括MPI归约；不是局部冻结谱半径 |\n| E_ref | 独立全局数组参考与共享原函数的基态RMS差 | 独立参考未逐扰动做Taylor；不得混写为独立参考Taylor余项 |\n'
term.write_text(s,encoding='utf-8')
csv_path=R/'revision/需要补充计算算例清单.csv'
csv_backup=R/'revision/history/pre_gcl_paper/需要补充计算算例清单.csv'
if not csv_backup.exists():csv_backup.write_bytes(csv_path.read_bytes())
records=list(csv.DictReader(csv_path.open(encoding='utf-8-sig',newline='')))
statuses={'C01':'已通过13配置/520扰动/780检查；生产幅值与时间独立性另做',
          'C02':'已通过25曲线/2直角/4一阶/4时间步入口；真实物理网格仍待验证',
          'C08':'作者指定冻结；当前不修改频率、采样、后处理及旧图',
          'C09':'算子修复及原生一致性已通过；生产反射/基流/幅相敏感性待完成',
          'P05':'作者指定冻结；当前不执行频谱重提取'}
for row in records:
    row['状态']=statuses.get(row['编号'],'待完成；以修复版冻结输入执行，详见最新Markdown清单')
if not any(row['编号']=='C11' for row in records):
    records.append({'编号':'C11','优先级':'P0','任务':'隐式路线与新保守度量适配','建议比较':'DPLUR/MF-GMRES/多重网格；区分真实残差与近似预条件','应交付证据':'几何缓存与边界一致性、真实残差下降、MPI一致性和生产收敛','对应审稿意见':'R1.8及修复后生产版本一致性','状态':'已定位旧解析几何/近似矩阵路径；尚未适配验收'})
with csv_path.open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
print('Current checklist and terminology records synchronized.')
