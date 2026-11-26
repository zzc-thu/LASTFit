"""Write evidence-grounded Chinese C02 report and update revision progress."""
from pathlib import Path
import json,math,sys,hashlib
case=Path(__file__).resolve().parents[1];v4=case.parents[1]
suite=case/'runs'/sys.argv[1]
data=json.loads((suite/'analysis.json').read_text(encoding='utf-8'))
assert data['measurement_status']=='COMPLETE'
cases={x['case']['name']:x for x in data['cases']}
def f(x):return f'{x:.3e}'
def m(rec,key,region=1,stat='rms'):return rec['metrics'][f'{key}:region{region}'][stat]
dynamic=[];static=[]
for model in [1,4]:
    for level in [1,2,3]:
        r=cases[f'm{model}_move1_L{level}_np1']
        sp=max(m(r,k) for k in ['metric_identity_x','metric_identity_y','metric_identity_z'])
        dynamic.append(f"| {model} | {'×'.join(map(str,r['grid']))} | {f(sp)} | {f(m(r,'time_GCL'))} | {f(m(r,'uniform_split_rhs'))} | {f(m(r,'metric_LF_dissipation'))} | {f(m(r,'integrated_uniform_drift'))} | {f(m(r,'integrated_uniform_drift',stat='max'))} |")
    r=cases[f'm{model}_move0_L3_np1']
    static.append(f"| {model} | {'×'.join(map(str,r['grid']))} | {f(m(r,'time_GCL'))} | {f(m(r,'uniform_split_rhs'))} | {f(m(r,'metric_LF_dissipation'))} | {f(m(r,'integrated_uniform_drift'))} |")
controls=[]
for x in data['Cartesian_controls']:
    controls.append(f"| {'运动' if x['moving'] else '静止'} | {f(x['uniform_rhs']['rms'])} | {f(x['GCL']['rms'])} | {f(x['drift']['max'])} |")
orderrows=[]
for model in [1,4]:
    for q in ['metric_identity_x','time_GCL','uniform_split_rhs','integrated_uniform_drift']:
        x=next(x for x in data['observed_orders'] if x['model']==model and x['moving']==1 and x['quantity']==q and x['region']==1)
        a='舍入／零值' if x['p_coarse_medium'] is None else f"{x['p_coarse_medium']:.3f}"
        b='舍入／零值' if x['p_medium_fine'] is None else f"{x['p_medium_fine']:.3f}"
        orderrows.append(f'| {model} | {q} | {a} | {b} |')
maxmpi=max(x['max_abs'] for x in data['MPI_comparisons'])
maxtime=max(m(r,'volume_time_derivative_error',stat='max') for r in data['cases'])
hotspot=next(x for x in data['dominant_error_locations'] if x['case']=='m1_move1_L3_np1' and x['field']=='final_drift.bin')
text=f'''# C02：三维动网格GCL与自由来流保持验证

日期：2026-11-25。生产基准：`dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`上的出口／极轴修复版。

**结论：25组曲线网格测量和2组直角网格对照已经完成；当前曲线网格实现未达到严格的离散GCL／自由来流保持。** 上一轮Taylor测试证明了原函数与切线的一致性，本轮验证的是不同性质，不能互相替代。

正式求解器源码及其已编译可执行文件保持不变；本轮只在`results/C02/`新增独立驱动、运行、数据分析和本报告。频率后处理、旧数值结果、原图、论文tex与PDF均未修改。

## 1. 实际测试环境

驱动调用正式 `Calculate_Jaco`、生产有限差分与MPI回调。无粘通量分裂段由 `Unified_Primal.f90`逐行提取，保留了随状态／度量变化的平滑LF耗散。提取范围、源文件哈希见 `results/C02/protocol.json`，不是用另写的一套Python方程代替生产代码。

本轮固定Select_Scheme=5，即生产五阶迎风通量差分及其中心部分、边界闭合；没有覆盖WENO等其他可选格式。诊断驱动编译启用边界检查，OMP／MKL每进程线程数固定为1。

均匀状态取ρ=1、速度(0.4,0.03,0.02)、p=1/(1.4×6²)。这里Mach_ref=6定义参考尺度，测试状态未冒充论文中的实际生产工况。γ=1.4；物理边界使用精确均匀状态，展向周期，极轴使用实际半周延拓；不施加与均匀流不相容的RH跳跃或无滑移壁面。

常规抛物前缘网格为13×9×12、25×17×24、49×33×48；三维椭圆抛物面极轴网格为12×9×12、24×17×24、48×33×48。两切向方向和法向均按同族细化。η分布为η+0.06 sin(πη)/π。H及V有非均匀的切向与时间变化，极轴构型的空间模式在Cartesian坐标中光滑。

每种几何、静止／运动、三档网格均比较1核和4核（2×2分区），共24组。另在最细三维运动网格将时间步减半，合计25组。网格运动从无量纲t=0.17开始，推进区间0.001，主步长10⁻⁴、10步；减半步长为5×10⁻⁵、20步。网格运动参数是本隔离诊断的定义，不是对原论文声波频率或采样的改动。

无粘几何／通量子系统使用RK4实际推进均匀状态，仅在精确边界重设均匀值，内部自由演化。各步保守量保持有限，末状态的密度和压力经原始全局数组逐点检查为正。这不是生产网格流场收敛、完整黏性算例或物理激波验证。

## 2. 度量和误差定义

令J为逆映射Jacobian，V_c=1/J，Aᵢⱼ=(ξᵢ)_xⱼ/J，Bᵢ=(ξᵢ)_t/J。测量

```
S_j = J * sum_i D_i(A_ij)
G   = J * [d(V_c)/dt + sum_i D_i(B_i)]
```

报告乘J后的物理尺度残差，防止原始计算单元体积随细化变小造成虚假的误差下降。L₂按1/J体积权重归一化；均匀流残差与漂移报告五个无量纲保守分量的混合RMS及最大绝对值。

除全域外，原始CSV另列固定物理范围的内部带和近极轴／近驻点带。几何体积的时间导数还用实际计算出的1/J在t±h、t±2h进行独立五点中心差分（h=10⁻⁴），与代码的invJacodt核对。

生产分裂残差又分解为中心部分和LF耗散部分。均匀状态下，中心部分对应空间度量误差与时间GCL误差；LF部分还包含

```
-J/2 * sum_i (D_i^+ - D_i^-)[sigma_i * Q_uniform]
```

代码的sigma_i含局部逆变速度、声速、度量及1/J，即使物理状态均匀也会随曲线网格变化，因此这部分不能先验视为零。

## 3. 直角网格对照

| 直角网格 | 均匀流残差RMS | 时间GCL残差RMS | 推进后最大漂移 |
|---|---:|---:|---:|
{chr(10).join(controls)}

该对照复用同一份通量与差分代码，仅移除壁面曲率、H的空间变化与η加密。结果表明测试环境可以保持均匀状态，曲线网格数据中的明显漂移不能直接归因于测试驱动一律不相容的边界。

## 4. 曲线运动网格结果

以下为1核全域体积加权结果；`空间度量`列是三个Cartesian分量各自RMS的最大值。

| 模型编号 | 网格 | 空间度量RMS | 时间GCL RMS | 均匀流RHS RMS | LF部分RMS | 推进漂移RMS | 推进漂移L∞ |
|---|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(dynamic)}

最细静止网格仍有均匀流残差和漂移：

| 模型编号 | 网格 | 时间GCL RMS | 均匀流RHS RMS | LF部分RMS | 推进漂移RMS |
|---|---|---:|---:|---:|---:|
{chr(10).join(static)}

因此，仅修改网格运动时间项不能消除这里观测到的全部自由来流误差。空间度量一致性与变系数耗散均需要考虑。

## 5. 细化、时间步与分区核查

运动网格全域RMS的实测细化指数如下，未套用内点形式阶数作为结果。

| 模型编号 | 量 | 粗→中指数 | 中→细指数 |
|---|---|---:|---:|
{chr(10).join(orderrows)}

空间度量及时间GCL误差随本组细化下降，但均匀流漂移不能据此写成机器精度保持，也不能由当前三档网格宣称已达到原格式的渐近形式阶数。L∞和局部区域是否单调应查原始表，不能只选有利范数。

常规模型最细运动网格的最大漂移点位于r={hotspot['r']:.6f}、η={hotspot['eta']:.6f}。该处初始均匀速度在壁面切向上的投影为{hotspot['wall_tangent_speed_regular']:.3e}；其位置接近逆变速度零线，与LF项的定位相符。没有独立改变δ作参数试验，不能把全部误差归因于δ的数值选择。

独立体积时间导数核对的最大误差为 **{f(maxtime)}**。这支持代码代数时间导数与实际Jacobian变化一致，但不是离散时间GCL本身已满足的证据。

1核／4核全局数组逐点比较的最大差为 **{f(maxmpi)}**；比较对象包括初始均匀流RHS和实际推进后的漂移。最细三维运动案例减半时间步后的最大漂移差为 **{f(data['time_step_half_comparison']['max_abs'])}**。完整数据见`MPI_comparisons`与`time_step_half_comparison`。

## 6. 对修复与返修状态的影响

- C01原函数／AD一致性结果仍成立；本轮没有改动其正式源码。
- C02的测量已经完成，但**严格自由来流保持未通过**，不能在论文或回复中标为“GCL已保证”。
- 若实施严格修复，需要同时设计保守空间度量、相容Jacobian／时间GCL和常量保持的耗散构造；只调整出口目标压力、强制替换一个时间导数或减小时间步不够。
- 新格式若落地，必须纳入同一AD原函数，重做Taylor、自由来流、正Jacobian及分区验证，再冻结新版本开展生产补算。
- 本轮结果没有证明旧图的误差大小，也不能把它当作原论文3.90%差异的唯一成因。

作者的后续范围选择已通过界面单独询问：实现严格GCL／自由来流修复，或先保留现有格式并完成误差说明。在收到范围选择前，不将本测量结果包装成已完成新离散格式。

## 7. 原始文件与复现

- 原生程序、提取脚本、编译与运行脚本：`results/C02/code/`。
- 主测试：`results/C02/runs/{suite.name}/`，含25组输入、原始metrics.csv、全局初始RHS与末状态漂移二进制、日志及完成标记。
- 汇总：`metrics_summary.csv`、`observed_orders.csv`、`dominant_error_locations.csv`、`analysis.json`。
- 直角网格对照：`results/C02/runs/affine_control_static/`与`affine_control_moving/`。
- 测试协议、提取源哈希：`results/C02/protocol.json`及`affine_control_protocol.json`。
- 交付核对：`results/C02/delivery_verification.json`，包含389个基准文件、13个修复文件、39个共用对象副本及主稿／生产可执行文件的校验。

主测试完成后，依次运行`python -B -S results/C02/code/analyze_gcl.py {suite.name}`、`python -B -S results/C02/code/write_gcl_report.py {suite.name}`即可重新汇总和生成报告；独立核对使用`python -B -S results/C02/code/verify_delivery.py`。原生计算须使用Intel oneAPI环境，分析脚本仅依赖Python标准库。

所有科学图片及生产源码均按运行前哈希再次核对；频率、采样设置与既有后处理保持不变。本报告未改论文tex/PDF，后续写入论文仍须按词句标红。
'''
report=v4/'revision/C02_三维动网格GCL与自由来流验证.md'
report.write_text(text,encoding='utf-8')
(case/'README.md').write_text(f'''# C02 原生验证

25组主测试与2组Cartesian对照已完成。**当前曲线网格实现未严格保持自由来流。** 详细报告：`../../revision/{report.name}`。

原始数据与分析：`runs/{suite.name}/`。正式求解器源码、频率处理、旧图与论文均未改。

编译使用生产修复版的冻结对象副本；调用实际度量、差分、MPI函数及逐行提取的生产通量分裂段。边界采用均匀状态相容条件，无粘子系统推进，未施加RH／无滑移条件。

在Intel oneAPI环境下：`powershell -File code/build_gcl.ps1`；`powershell -File code/run_gcl.ps1 -SuiteName 新名称`。直角控制由`prepare_affine_control.py`生成，使用单独可执行文件，不能替代曲线主测试。
''',encoding='utf-8')
status=dict(date='2026-11-25',measurement_complete=True,strict_GCL_and_free_stream_preservation=False,production_source_modified=False,frequency_modified=False,native_main_cases=25,native_Cartesian_controls=2,report=str(report.relative_to(v4)),analysis=str((suite/'analysis.json').relative_to(v4)),followup='Scientific scope choice requested asynchronously; conservative metrics/time-GCL/dissipation design remains pending.')
(case/'status.json').write_text(json.dumps(status,ensure_ascii=False,indent=2),encoding='utf-8')
summary='\n## 2026-11-25 后续计算进展\n\n- C01：出口／极轴修复版已完成13组原生Taylor验收；生产补算及不同物理工况的验证仍按原清单执行。\n- C02：已完成25组三档网格、静止／运动、1／4核测量及2组直角网格对照。曲线网格存在高于舍入误差的自由来流漂移，严格保持尚未通过；见[详细报告](C02_三维动网格GCL与自由来流验证.md)。不能把“运行完成”当作“GCL已满足”。\n- C09：已完成零压差／松弛／超声速透传的隔离检查；反射、平均场与壁压幅相敏感性仍未完成。\n- C08/P05：按作者指示冻结频率后处理、旧数据与图片，仅保留正文采样分辨率解释。\n\n以下保留原始补算计划；其中历史“未执行”状态以上述进展及各结果报告为准。\n'
p=v4/'revision/需要补充计算算例清单.md';s=p.read_text(encoding='utf-8')
if '## 2026-11-25 后续计算进展' not in s:s=s.replace('\n', '\n'+summary,1)
p.write_text(s,encoding='utf-8')
p=v4/'README.md';s=p.read_text(encoding='utf-8')
if '## C02三维几何守恒验证' not in s:s+='\n## C02三维几何守恒验证\n\n已完成25组曲线网格测量与2组直角对照，发现曲线网格未达到严格自由来流保持；测量结果和待修复范围见[报告](revision/C02_三维动网格GCL与自由来流验证.md)。正式求解器仍为上轮Taylor通过的冻结版本，未修改频率处理、旧图或主稿。\n'
p.write_text(s,encoding='utf-8')
p=v4/'revision/delivery_manifest.json';d=json.loads(p.read_text(encoding='utf-8-sig'))
d['C02']=status
d['readiness']='Working revision: Taylor consistency passed; C02 measured a free-stream/GCL defect, strict repair and remaining production evidence pending.'
p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(status,ensure_ascii=True))
