"""Publish only verified solver/Taylor evidence; do not edit manuscript or figures."""
from pathlib import Path
import sys,json,hashlib,difflib,zipfile
root=Path(__file__).resolve().parents[1];v4=root.parents[1]
suite=v4/'results/operator_taylor'/sys.argv[1]
data=json.loads((suite/'analysis.json').read_text(encoding='utf-8'))
assert data['status']=='PASS' and data['native_cases']==13
baseline=root.parent/'LASTFit_dd59ee8e59a3_baseline'
lock=json.loads((root.parent/'baseline_lock.json').read_text(encoding='utf-8'))
assert lock['commit']==data['baseline']
bad=[]
for entry in lock['files']:
    p=baseline/entry['path']
    if hashlib.sha256(p.read_bytes()).hexdigest()!=entry['sha256']:bad.append(entry['path'])
assert not bad,bad
exe=root/'build_repaired/SFSolver.exe';assert exe.exists()
buildlog=(root/'build_repaired/build.log').read_text(encoding='utf-8',errors='replace')
assert 'error #' not in buildlog.lower() and 'fatal error' not in buildlog.lower()
provenance=json.loads((root/'tools/ad_provenance.json').read_text(encoding='utf-8-sig'))
for name,sha in provenance['files'].items():
    assert hashlib.sha256((root/'src'/name).read_bytes()).hexdigest()==sha,name
unchanged_frequency=[]
for p in [baseline/'src/Read_Para.f90',baseline/'src/Config.cfg',*(baseline/'src/Config_Cases').glob('*')]:
    if p.is_file():
        relative=p.relative_to(baseline)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==hashlib.sha256((root/relative).read_bytes()).hexdigest(),relative
        unchanged_frequency.append(str(relative))
patch=[];changes=[]
for p in sorted((root/'src').rglob('*')):
    if not p.is_file():continue
    relative=p.relative_to(root);old=baseline/relative
    sha=hashlib.sha256(p.read_bytes()).hexdigest()
    if old.exists() and hashlib.sha256(old.read_bytes()).hexdigest()==sha:continue
    if p.suffix not in ['.f90','.md'] and p.name!='Makefile':continue
    before=old.read_bytes().decode('utf-8').splitlines(True) if old.exists() else []
    after=p.read_bytes().decode('utf-8').splitlines(True)
    for line in difflib.unified_diff(before,after,fromfile='a/'+relative.as_posix() if old.exists() else '/dev/null',tofile='b/'+relative.as_posix(),n=3):
        patch.append(line if line.endswith('\n') else line+'\n\\ No newline at end of file\n')
    changes.append(dict(path=relative.as_posix(),status='modified' if old.exists() else 'added',sha256=sha,old_sha256=hashlib.sha256(old.read_bytes()).hexdigest() if old.exists() else None))
(root/'repair_vs_dd59.patch').write_bytes(''.join(patch).encode('utf-8'))
manifest=dict(baseline=data['baseline'],baseline_files_verified=len(lock['files']),baseline_unchanged=True,changes=changes,production_build='build_repaired/SFSolver.exe',production_exe_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),ad_generation=provenance,native_suite=str(suite.relative_to(v4)),native_validation_status='PASS',native_cases=13,taylor_evaluations=data['native_taylor_evaluations'],direction_region_checks=data['direction_region_checks'],frequency_configuration_unchanged=unchanged_frequency,scientific_figures_unchanged=True,manuscript_changed_in_this_solver_step=False,limits=data['validation_boundary'])
frequency_policy=json.loads((v4/'revision/frequency_sampling_policy.json').read_text(encoding='utf-8-sig'))
tex=v4/'cpc_new_CPCstyle_CPC_v4.tex'
assert hashlib.sha256(tex.read_bytes()).hexdigest()==frequency_policy['tex_sha256']
pdf_checks=json.loads((v4/'revision/pdf_revision_checks.json').read_text(encoding='utf-8-sig'))
assert hashlib.sha256((v4/'output/pdf/manuscript_v4_text_revision.pdf').read_bytes()).hexdigest()==pdf_checks['pdf_sha256']
manifest['manuscript_tex_sha256']=frequency_policy['tex_sha256']
manifest['manuscript_pdf_sha256']=pdf_checks['pdf_sha256']
replay=v4/'results/operator_taylor/clean_build_replay/replay_comparison.json'
replay_check=json.loads(replay.read_text(encoding='utf-8'))
assert all(x['byte_identical'] for x in replay_check.values())
manifest['clean_build_replay']=replay_check
(root/'repair_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
rows=[]
for case in data['cases']:
    primary={x['region']:x for x in case['primary']}
    r=primary['R_all'];a=primary['A_all']
    rows.append(f"| {case['case']['name']} | {r['p_E1']:.5f} / {r['p_E2']:.5f} | {a['p_E1']:.5f} / {a['p_E2']:.5f} | {case['production_E0_max']:.3e} | {case['LNS_entry_max']:.3e} |")
e0max=max(x['production_E0_max'] for x in data['cases']);lnsmax=max(x['LNS_entry_max'] for x in data['cases'])
maxrd=max(x['R_relative_rms'] for x in data['decomposition']);maxad=max(x['A_relative_rms'] for x in data['decomposition'])
report=f'''# 出口、极轴与非线性／AD统一修复及原生Taylor检验

日期：2026-11-25。修复基准：`{data['baseline']}`。结果：**本报告范围内的原生离散算子检验通过**。

## 1. 完成的源代码修改

所有修改均位于 `code/LASTFit_repair/`，原始389文件快照重新逐文件SHA256核对，保持未修改。未使用外部仓库后续HEAD代码。完整差异见 `code/LASTFit_repair/repair_vs_dd59.patch`，文件级哈希见 `repair_manifest.json`。

- 唯一受维护的完整原函数为 `src/Unified_Primal.f90:sf_coupled_primal`，同时返回流场残差、激波加速度、法向量和保守量边界投影。生产 `Calculate_Flux` 经 `Shared_Production.f90` 调用它；LNS右端使用从它重新生成的切线。
- 亚声速出口只替换入射声学特征，保留出射特征和几何通量项。参考压力统一为求解器压力尺度下的 `p_inf=1/(gamma*Mach_ref^2)`。压力松弛按当前声学特征的归一化写入；超声速时原通量导数原样通过。
- 原完整特征矩阵中 `P_Jinv(2,2)` 和 `P_Jinv(3,2)` 的速度分量误写也已在独立对照实现中修正。共享实现直接使用等价的入射声学秩一修正，避免重构无须改动的三个对流特征。
- 对ModelType 2/3/4复用生产差分及半周跨极轴通信：Cartesian物理量偶延拓，xi导数奇延拓，变换黏性通量Fhat为偶、Ghat/Hhat为奇。极轴首点保留跨极轴模板；常规几何入口同时正确分派至奇异坐标指标计算，覆盖非定常RK入口。
- 激波速度／法向变化的乘积求导补全三维法向导数项。壁面、入口及激波的保守量投影统一，并对同一投影生成切线。壁面实际基准逻辑是外推压力、指定或外推温度、从EOS恢复密度，不能以源码中的旧注释替代实际语句。
- LNS切线在固定基流与平均上游状态处计算，上游扰动和其随体时间导数作为种子。LNS边界更新复用同一切线返回的保守量投影；非线性RK各阶段先更新既有强迫，再计算耦合残差。

## 2. 可复现AD与编译

本地使用Tapenade 3.16（2026-11-20 develop构建）正向模式重新生成 `Unified_Primal_d.f90` 和 `Shared_Boundary_d.f90`。未手工改写生成的非线性导数代数。全部MPI／有限差分回调是共用的线性映射，切线回调对原值和种子分别应用同一映射。工具、输入、输出哈希及精确head参数见 `tools/ad_provenance.json`。生成过程未上传源代码。

完整生产求解器已从当前活动源文件在独立 `build_repaired/` 目录编译链接通过；使用Intel Fortran及Intel MPI，启用 `/Od /check:bounds /traceback /heap-arrays`。原先独立维护的CompleteFlux及LNS_shockBC生成副本已排除出活动Makefile；仅为追溯保留，不能当作现生产入口。

## 3. 测试对象与验收规则

使用原生Fortran／MPI驱动，不是Python重写方程、有限差分冒充AD或只做标量代数检查。两个合成光滑网格分别为常规抛物前缘25×17×16和带跨极轴的三维椭圆抛物面24×17×16。基准激波速度取非零光滑分布，以覆盖法向变化与激波速度的乘积项。它们是算子诊断状态，**不是已收敛的生产流场，也不是原论文HIFiRE网格**。

13组测试覆盖常规／极轴分支、1／2／4核（4核为2×2分区）、亚声速／超声速出口、等温／绝热壁面，以及一阶／五阶空间分支。三维几何的实际ModelType测试编号为4；2/3共用的极轴代码路线已接入，但各自真实生产几何未单独补跑。

每组测试分别扰动Q、H、V、Q+H+V及上游状态／随体时间导数。幽灵层种子故意与所属内部点不一致，必须通过实际MPI、周期交换和跨极轴延拓恢复。对每个方向取 `a=1,10^-1,...,10^-7`，记录 `E1=||F(q+a*d)-F(q)||` 和 `E2=||F(q+a*d)-F(q)-a*AD(d)||`。流场5个保守分量、出口、近极轴／左端、壁面、激波加速度及边界投影分别检查。

斜率预设取a=1至0.01；只有末点已达到按基准函数量级和AD原值差异定义的舍入阈值时，改用首个十倍区间1至0.1，未从多个区间挑选最优斜率。E1验收范围0.85—1.15，E2范围1.8—2.2。精确线性或已达舍入噪声的局部分量单列为 `ROUNDING_OR_LINEAR`，不虚报二阶斜率。完整780项方向／区域结果见 `taylor_orders.csv`。

## 4. 主要结果

下表列出联合Q+H+V方向；斜率为E1 / E2。E0列同时核对独立修正dd59实现和生产入口，LNS列为实际RHS与BC入口差异。

| 测试 | 残差斜率 E1 / E2 | 激波加速度斜率 E1 / E2 | 最大E0 RMS | LNS入口最大RMS差 |
|---|---:|---:|---:|---:|
{chr(10).join(rows)}

全部13组、520次Taylor扰动计算及780项方向／区域检查通过。独立生产／原函数最大E0 RMS为 **{e0max:.3e}**，实际LNS入口最大RMS差为 **{lnsmax:.3e}**。不是只比较同一函数的两次调用：独立对照保留了dd59生产通量与边界实现，仅修正出口目标、归一化和两个特征矩阵分量。

MPI分区比较对全局重组后的残差、激波加速度及联合方向JVP逐点进行，常规与极轴低速案例比较1／2／4核，高速案例比较1／4核。最大相对RMS差：流场 **{maxrd:.3e}**，激波加速度 **{maxad:.3e}**。原始全局数组保存在各案例 `base.bin` 和 `joint_jvp.bin`，未以范数相等代替逐点比较。

从独立完整编译目录重新链接原生驱动后，另行回放了4核三维极轴案例；其全局残差／加速度和联合JVP原始二进制与验收用例逐字节相同，见 `results/operator_taylor/clean_build_replay/replay_comparison.json`。

另有独立出口零压差、指定松弛量、超声速透传、极轴偶／奇半周映射、旧单侧模板差异的原生检查。原基准在均匀且p=p_inf的出口测试中出现非零修正，修复后为零，形成有效反例对照。常规构型同时覆盖Uxi=0处的LF平方根平滑。

每组还完成一次实际非定常RK4调用，状态保持有限，密度和激波高度为正；这只检验阶段接线及有限性，不能当成时间精度、稳定时间步或生产收敛验证。

## 5. 尚不能由本轮证明的内容

- 生产网格收敛、时间收敛、长期非线性／LNS响应、反射率、壁面幅相误差与原图是否需重算，仍需按返修算例清单补算。
- 不能把本轮结果写成旧dd59生成切线已通过，也不能据此认定3.90%差异的唯一原因。
- 未检验声速分支切换点或出口回流；Taylor斜率对应固定且远离声速切换的正向出口分支。
- 隐式近似Jacobian／预条件器的精度、并行性能和大网格内存尚未验证。当前LNS边界为保证同源，复用了完整耦合切线，计算成本尚未专门优化。
- 实际时间强迫驱动仅测试了本文使用的Pert_Type=1快声波；其余强迫生成分支不在本轮验收范围内。

## 6. 频率与论文文件

按作者安排，本轮不改输入频率、采样设置、后处理脚本、既有数值数据或23张科学图片。Read_Para、Config及Config_Cases与dd59逐文件核对保持一致；原图哈希与本轮开始一致。频率问题仍只沿用上轮正文中的有限采样解释。

本次为代码和算子验证交付，未改论文主tex或PDF，避免在生产补算完成前改写原结果。后续若把本轮方法和检验写入论文，仍须仅将新增／替换词句标红。

## 7. 复现入口

在已加载Intel oneAPI编译环境的PowerShell中，从 `code/LASTFit_repair` 执行：

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/build_windows.ps1 -BuildName build_repaired
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/build_operator.ps1 -Driver tests/native_taylor.f90
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/run_native_suite.ps1 -SuiteName a_new_suite_name
E:/Tools/Python312/python.exe -B -S tools/analyze_native_suite.py a_new_suite_name
```

现有原始结果：`results/operator_taylor/{suite.name}/`。此前development及中断的acceptance_01／02保留为开发记录，不纳入通过统计。完整状态、编译与测试可执行文件哈希见 `repair_manifest.json`。
'''
reportpath=v4/'revision/出口极轴修复与Taylor测试报告.md'
reportpath.write_text(report,encoding='utf-8')
(root/'REPAIR_STATUS.md').write_text(f'''# 修复状态（2026-11-25）

已基于 `{data['baseline']}` 完成生产NS／LNS的共享原函数、出口及极轴接入，完整编译通过。原生Taylor验收13组、520次扰动计算、780项方向／区域检查通过；包含实际LNS入口和RK4阶段调用。

详情见 `../../revision/出口极轴修复与Taylor测试报告.md`；原始结果在 `../../results/operator_taylor/{suite.name}/`。逐文件记录见 `repair_manifest.json`，相对基准完整补丁见 `repair_vs_dd59.patch`。

生产可执行文件是 `build_repaired/SFSolver.exe`。`build_initial/SFSolver.exe` 是修复前编译留存，不能用它运行新代码；同目录operator_test.exe是本轮原生测试驱动，不是生产求解器。

原始389文件基准保持未修改。活动入口由Makefile确定，旧CompleteFlux／LNS_shockBC生成副本为只读追溯保留，已排除出生产编译。

本轮没有生产收敛、反射率、时间精度、大网格性能或原论文图的重算结论。频率、后处理、既有数据与科学图片均保持不动。论文主tex与PDF未在本代码步骤中改写。
''',encoding='utf-8')
print(json.dumps(dict(report=str(reportpath),baseline_files_verified=len(lock['files']),changed_sources=len(changes),production_exe_sha256=manifest['production_exe_sha256'],native_suite=data['status']),ensure_ascii=False))
