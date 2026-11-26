from pathlib import Path
import csv,hashlib,json
R=Path(__file__).resolve().parents[1];D=R/'revision';repo=R/'code/LASTFit_implicit_repair'
I=json.loads((R/'results/implicit_native/acceptance_01/analysis.json').read_text(encoding='utf-8'))
T=json.loads((R/'results/operator_taylor/acceptance_implicit_01/analysis.json').read_text(encoding='utf-8'))
P=json.loads((R/'results/production_preflight/coarse_03/analysis.json').read_text(encoding='utf-8'))
M=json.loads((repo/'repair_manifest.json').read_text(encoding='utf-8'))
maxima={k:max(c['values'][k] for c in I['cases']) for k in I['cases'][0]['values']}
rows=[]
for c in P['cases']:
    if c['case'].endswith('_np1'):
        rows.append('| '+c['case'].removesuffix('_np1')+' | '+'×'.join(map(str,c['grid']))+' | '+f"{c['J_min']:.4e} | {c['rho_min']:.4e} | {c['p_min']:.4e} | {c['H_min']:.4e} | {c['first_wall_spacing_min']:.4e}—{c['first_wall_spacing_max']:.4e} |")
max_mpi=max(v['relative'] for v in I['MPI_comparisons'])
report=f'''# 隐式路线修复与生产准备报告

日期：2026-11-25。唯一基准：`{M['baseline']}`。本轮工作目录：`code/LASTFit_implicit_repair`，独立继承已验收的`LASTFit_gcl_repair`，未覆盖旧版代码、结果或v3手稿。

## 已完成的短项

1. **GMRES真实缺陷修复**：重启时以实际残差范数初始化Givens右端，按真正使用的Krylov列数回代；处理零右端、正好闭合的Krylov空间、奇异算子及预算耗尽。双遍MGS使用全局点积，更新后重算真线性残差，不依据错误缩放后的估计残差接受修正。
2. **MPI向量长度**：将原来的全局`Nx×(Ny−1)×Nz×5`误用改为本地所有点数，另加本地H/V分量；避免并行进程中未写满的向量尾部和多余分配。
3. **共享AD矩阵乘积**：在冻结的`UconsOld/H_old/V_old`上调用现有共享生成切线，构成`A d=d/dt−F′d`。不再用有限差分扰动全局生产状态。未手工编辑生成的AD代数，也未改动原函数、GCL或边界核心。
4. **隐式入口和状态**：两个GMRES入口统一；线性真残差达不到既有容差0.1时拒绝该修正。DPLUR先准备旧解析近似系数，再刷新共享残差；接受更新后再次刷新共享几何及物理缓存。DPLUR矩阵仍是近似矩阵，不冒称等于新保守度量的完整AD Jacobian。
5. **空选项拒绝**：指定提交的多重网格是空框架，原主程序只会空循环；现在在分区和网格分配前报错。尚未接入的GMRES预条件选项及未知求解器编号也明确拒绝。实际生产可执行文件验证了94／95／96三个预期退出码。
6. **真实网格初始化修复**：零步圆柱检查发现`Initial_Grid.f90`球头半边数组拼接越界，根因不是MPI独有。改为适用于奇偶点数的有符号对称聚点参数；另修复二维挤出坐标的周期ghost，把坐标按仿射平移展开，保留原物理展向间距。旧注释含非UTF-8字节，采用保留原字节的读写和补丁生成，没有丢弃或替换原注释字节。
7. **输入准备与论文同步**：准备圆柱、钝锥共6份同族细化设计，明确温度比与来源；保留频率及采样字段。论文新增AD隐式作用和初始化验证，继续逐词标红；长时间计算单独列出。

## 短验证的实际证据

- 全部43个生产单元完成独立检查构建；后续只对初始化单元和零步驱动重编译、重新链接。实际生产程序SHA256：`{M['production_exe_sha256']}`。选项：`/Od /fpp /heap-arrays /traceback /Qmkl /check:bounds`，不是优化性能构建。
- **13组隐式配置通过**：常规／极轴、1／2／4核、亚／超声速出口、一阶／五阶、等温／绝热。共有221条诊断记录，其中182条有显式数值阈值；另外做12组全局数组分区比较。
- 已知解的耦合线性系统最大真相对残差：`{maxima['coupled_true_linear_residual']:.6e}`；最大解误差：`{maxima['coupled_known_solution_error']:.6e}`。实际生产作用与显式种子AD参考的最大相对差：`{maxima['production_action_AD_relative_error']:.6e}`。
- 矩阵乘积对流场、激波状态、残差和几何缓存的改写为0。实际GMRES单步的最大真线性相对残差为`{maxima['GMRES_step_true_linear_residual']:.6e}`，低于保留的0.1容差；DPLUR／GMRES接受状态与共享度量刷新之间的缓存差均为0。
- 隐式全局作用／解数组的最大1／2／4核缩放差为`{max_mpi:.6e}`。零右端、精确Krylov闭合、重新起动、不能满足容差时的失败返回分别验证，未把失败返回强行标作收敛。
- **完整Taylor回归再次通过**：13配置、520扰动、780方向／区域检查，记录在`results/operator_taylor/acceptance_implicit_01`。沿用原方向尺度、拟合区间规则与阈值，未放宽验收。
- 初始化修复在完整Taylor结束后进行，变化文件仅为`Initial_Grid.f90`及零步驱动；Taylor实际调用的共享原函数、GCL、边界及生成切线逐文件哈希与验收阶段相同。初始化修改由下面的真实网格测试独立覆盖，不把合成Taylor网格冒称为生产几何。

## 真实几何零步检查

圆柱、倾斜钝锥、抛物前缘、紧凑HIFiRE各做1／4核，共8次。调用实际网格生成器、投影及完整非线性残差，**不执行任何时间步**。全部物理节点J、ρ、p、H为有限正值，初始残差和激波加速度有限。比较坐标、守恒量、Jacobian、各分量RHS和激波H/V/a_s共17个字段，四种几何共68项分区比较，最大缩放差为`{P['maximum_scaled_MPI_difference']:.6e}`，低于预设10⁻¹⁰阈值。

| 几何 | 网格 | 最小J | 最小ρ | 最小p | 最小H | 首层壁面距离范围 |
|---|---|---:|---:|---:|---:|---:|
'''+ '\n'.join(rows)+f'''

所有量为对应输入参考尺度下的无量纲值。对称头部分布还独立检查奇／偶点数的端点、单调性、中心及51／101点嵌套一致性，最大误差`{max(c['head_distribution_error'] for c in P['cases']):.6e}`。这里不是空间网格收敛或实际HIFiRE生产网格的最终验收。

## 保留的失败与未完成项

- `results/production_preflight/coarse_01`保留原球头越界的边界检查堆栈；`coarse_02`是启动脚本在计算前退出的开发记录。正式验收为`coarse_03`，没有覆盖失败目录。
- 个别合成状态的单步非线性RHS比值略高于1。这些状态不是稳态解，验收只要求线性作用、线性真残差、可接受状态和缓存一致性；不以单步结果宣称隐式全局收敛。全部原始比值保留在`implicit_contracts.csv`／`summary.csv`。
- 粘性基流收敛、空间／时间误差、幅值标度、出口反射、真三维NS—LNS响应、优化性能与并行扩展均未在本轮完成，详见[长时间计算清单](长时间计算任务清单.md)。Linux构建、历史输入溯源及缺原始绘图数据也单独保留，不混称为长时计算。
- 多重网格没有在本轮实现；DPLUR没有被重写成完整AD预条件器，GMRES当前无预条件。需要大CFL鲁棒性或更高效率时，应先做实际问题的先导运行与相应算法开发。

## 交付与复现

- `code/LASTFit_implicit_repair/repair_manifest.json`：22个相对dd59的源文件改动，原始389文件、旧GCL副本和核心哈希均核对；完整补丁在该目录的`repair_vs_dd59.patch`，独立应用并比对目标文件哈希通过。
- `code/LASTFit_dd59_implicit_repair_source.zip`：完整源码、构建和短测试脚本、必要参考输入及验收摘要。解压根目录按v4的code/inputs/results/revision布局组织；没有自动启动生产任务。
- `results/implicit_native/acceptance_01`：13组隐式；`runtime_guards_01`：3个实际入口拒绝测试。
- `results/production_preflight/coarse_03`：8次零步原始输入、日志、字段及分析。
- `inputs/production_designs_v4`：6份新细化设计，仍标记`ready_for_production=false`，粗网格初始化通过不等于已收敛。
- 旧频率、采样、后处理和23张原图不变；未生成新的生产流场、谱图或性能结果。原v3不改动。
'''
(D/'隐式路线修复与生产准备报告.md').write_text(report,encoding='utf-8')
readiness=dict(date='2026-11-25',code='code/LASTFit_implicit_repair',native_implicit='PASS',Taylor='PASS',
 zero_step_physical_grids='PASS (8 cases; 68 field comparisons)',ready_for_production=False,
 design_configs=6,production_flows_started=False,frequency_sampling_changed=False,
 remaining=['Production convergence and accuracy','3D NS/LNS response','Outlet reflection','Optimized performance','Historical input/data provenance','Linux build'],
 long_run_list='revision/长时间计算任务清单.md')
(R/'inputs/production_readiness_after_short_checks.json').write_text(json.dumps(readiness,ensure_ascii=False,indent=2),encoding='utf-8')
for filename in ['需要补充计算算例清单.md','审稿意见逐条对照.md']:
    p=D/filename;s=p.read_text(encoding='utf-8')
    note='> **最新短项结果**：隐式路线13组、完整Taylor 780项、4种真实几何8次零步及68字段分区比较已通过；球头初始化越界和仿射周期坐标ghost已修复。详见[本轮报告](隐式路线修复与生产准备报告.md)及[长时间计算清单](长时间计算任务清单.md)。物理基流收敛、幅相／反射和性能仍待完成。\n\n'
    if not s.startswith('> **最新短项结果**'):p.write_text(note+s,encoding='utf-8')
print(json.dumps(dict(report='revision/隐式路线修复与生产准备报告.md',implicit_cases=13,Taylor_checks=780,preflight_cases=8,preflight_MPI_fields=68,production_runs_started=False),ensure_ascii=False))
