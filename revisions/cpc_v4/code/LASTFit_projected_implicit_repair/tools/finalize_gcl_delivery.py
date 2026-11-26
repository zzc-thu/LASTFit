"""Publish only passing GCL/Taylor evidence; leave manuscript and old evidence intact."""
from pathlib import Path
import json,hashlib,difflib,zipfile,subprocess,sys
root=Path(__file__).resolve().parents[1];v4=root.parents[1]
taylor=v4/'results/operator_taylor'/sys.argv[1]
grid=v4/'results/C02_repair/runs'/sys.argv[2]
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
t=read(taylor/'analysis.json');g=read(grid/'analysis.json')
first=read(v4/'results/C02_repair/runs/first_order_controls/analysis.json')
assert first['status']=='PASS' and len(first['cases'])==4
assert read(v4/'results/C02_repair/runs/first_order_controls/run_manifest.json')['production_sources']==read(grid/'run_manifest.json')['production_sources']
cfl=read(v4/'results/CFL_contract/analysis.json');assert cfl['status']=='PASS' and len(cfl['cases'])==4
assert t['status']=='PASS' and t['native_cases']==13
assert g['measurement_status']=='COMPLETE' and g['strict_free_stream_preservation']=='PASS'
lock=read(v4/'code/baseline_lock.json');base=v4/'code/LASTFit_dd59ee8e59a3_baseline'
assert lock['commit']==t['baseline']
assert all(sha(base/x['path'])==x['sha256'] for x in lock['files'])
parent=read(v4/'code/LASTFit_repair/repair_manifest.json')
assert all(sha(v4/'code/LASTFit_repair'/x['path'])==x['sha256'] for x in parent['changes'])
ad=read(root/'tools/ad_provenance.json')
assert all(sha(root/'src'/n)==h for n,h in ad['files'].items())
delivery=read(v4/'revision/delivery_manifest.json')
integrity=read(root/'integrity_verification.json');assert integrity['status']=='PASS'
assert integrity['production_exe_sha256']==sha(root/'build_gcl/SFSolver.exe')
assert sha(v4/'cpc_new_CPCstyle_CPC_v4.tex')==delivery['tex_sha256']
assert sha(v4/'output/pdf/manuscript_v4_text_revision.pdf')==delivery['pdf_sha256']
freq=[]
for p in [base/'src/Read_Para.f90',base/'src/Config.cfg',*(base/'src/Config_Cases').rglob('*')]:
 if p.is_file():
  rel=p.relative_to(base);assert sha(root/rel)==sha(p);freq.append(rel.as_posix())
for name,h in read(grid/'run_manifest.json')['scientific_figures'].items():assert sha(v4/'Figure'/name)==h

changes=[];patch=[]
for p in sorted((root/'src').rglob('*')):
 if not p.is_file() or (p.suffix!='.f90' and p.name!='Makefile'):continue
 rel=p.relative_to(root);old=base/rel
 if old.exists() and sha(old)==sha(p):continue
 before=old.read_bytes().decode('utf-8').splitlines(True) if old.exists() else []
 after=p.read_bytes().decode('utf-8').splitlines(True)
 for line in difflib.unified_diff(before,after,fromfile='a/'+rel.as_posix() if old.exists() else '/dev/null',tofile='b/'+rel.as_posix(),n=3):
  patch.append(line if line.endswith('\n') else line+'\n\\ No newline at end of file\n')
 changes.append(dict(path=rel.as_posix(),status='modified' if old.exists() else 'added',sha256=sha(p),old_sha256=sha(old) if old.exists() else None))
(root/'repair_vs_dd59.patch').write_bytes(''.join(patch).encode('utf-8'))
manifest=dict(baseline=lock['commit'],baseline_files_verified=len(lock['files']),baseline_unchanged=True,
 parent_C01_unchanged=True,changes=changes,production_build='build_gcl/SFSolver.exe',
 production_exe_sha256=sha(root/'build_gcl/SFSolver.exe'),ad_generation=ad,
 native_suite=str(taylor.relative_to(v4)),grid_suite=str(grid.relative_to(v4)),
 native_validation_status='PASS',GCL_validation_status='PASS',
 native_cases=t['native_cases'],taylor_evaluations=t['native_taylor_evaluations'],direction_region_checks=t['direction_region_checks'],
 grid_main_cases=g['native_cases'],Cartesian_control_cases=2,first_order_free_stream_controls=4,CFL_contract_cases=4,
 frequency_configuration_unchanged=freq,scientific_figures_unchanged=True,
 manuscript_changed_in_this_solver_step=False,manuscript_tex_sha256=delivery['tex_sha256'],manuscript_pdf_sha256=delivery['pdf_sha256'],
 limits='Native shared nonlinear/AD operator, compatible-boundary inviscid moving-grid free-stream and analytic geometry refinement. No production HIFiRE rerun, reflection/phase study, full-grid performance or fully discrete integral-conservation proof.')
(root/'repair_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
# Existing verified byte-preserving patch checker, with a distinct target prefix.
p=root/'tools/check_patch.py';s=p.read_text(encoding='utf-8').replace('repair_patch_verification','gcl_patch_verification');p.write_text(s,encoding='utf-8')
subprocess.run([sys.executable,'-B','-S',str(p)],check=True)
manifest['patch_verification']=read(root/'patch_verification.json')
(root/'repair_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')

def metric(r,key,stat='rms',region=1):return r['metrics'][f'{key}:region{region}'][stat]
records={x['case']['name']:x for x in g['cases']}
old=read(v4/'results/C02/runs/characterization_01/analysis.json')
oldrec={x['case']['name']:x for x in old['cases']}
comparison=[];geotable=[];order=[]
for m in [1,4]:
 for lev in [1,2,3]:
  n=f'm{m}_move1_L{lev}_np1';r=records[n]
  comparison.append(f"| {m} | {'×'.join(map(str,r['grid']))} | {metric(oldrec[n],'integrated_uniform_drift'):.3e} | {metric(r,'uniform_split_rhs'):.3e} | {metric(r,'time_GCL',stat='max'):.3e} | {metric(r,'integrated_uniform_drift',stat='max'):.3e} |")
  geotable.append(f"| {m} | {lev} | {metric(r,'cofactor_analytic_relative_error'):.3e} | {metric(r,'volume_analytic_relative_error'):.3e} | {metric(r,'grid_flux_analytic_error'):.3e} |")
 for key in ['cofactor_analytic_relative_error','volume_analytic_relative_error','grid_flux_analytic_error']:
  e=next(x for x in g['observed_orders'] if x['model']==m and x['moving']==1 and x['quantity']==key and x['region']==1)
  assert e['fine']<e['medium']<e['coarse'],e
  order.append(f"| {m} | {key} | {e['p_coarse_medium']:.3f} | {e['p_medium_fine']:.3f} |")
joint=[]
for r in t['cases']:
 p={x['region']:x for x in r['primary']}
 def ff(a):return '线性／舍入' if a is None else f'{a:.4f}'
 joint.append(f"| {r['case']['name']} | {ff(p['R_all']['p_E2'])} | {ff(p['A_all']['p_E2'])} | {r['production_E0_max']:.3e} | {r['LNS_entry_max']:.3e} |")
max_rhs=max(metric(r,'uniform_split_rhs','max') for r in g['cases'])
max_gcl=max(metric(r,'time_GCL','max') for r in g['cases'])
max_drift=max(metric(r,'integrated_uniform_drift','max') for r in g['cases'])
max_vt=max(metric(r,'volume_time_derivative_error','max') for r in g['cases'])
max_fd=max(metric(r,'volume_time_five_point_error','max') for r in g['cases'])
max_scl=max(metric(r,key,'max') for r in g['cases'] for key in ['metric_identity_x','metric_identity_y','metric_identity_z'])
max_scl_rms=max(metric(r,key) for r in g['cases'] for key in ['metric_identity_x','metric_identity_y','metric_identity_z'])
report=f'''# GCL／自由来流修复及重新验收

日期：2026-11-25。原始基准：`{lock['commit']}`。修复目录：`code/LASTFit_gcl_repair/`。

**本报告范围内的验收通过：13组原生Taylor、25组曲线网格及2组直角网格对照。** 上一轮C01代码和C02缺陷测量均保持不动，新代码由dd59及已核验C01修改建立，完整差异见`repair_vs_dd59.patch`。389个原始文件、C01的13个修复文件和原图哈希重新核对通过。

## 1. 修复内容与共享原函数

1. `Shared_GCL.f90`统一定义保守空间余因子、离散体积、体积时间导数和网格运动通量；`Calculate_Jaco`及其极轴入口与非线性原函数调用同一份代码。
2. 空间度量采用非对称保守旋度势形式，与通量中心部分使用相同的差分、边界闭合、MPI和极轴奇偶延拓。体积V使用同一势的离散散度定义，Vt为这个实际离散体积的代数导数；时间通量同时构造，避免只替换时间项而留下不一致的体积。
3. LF分裂改用每个方向随当前状态／几何重新计算的光滑全域p范数上界，空间固定；常量状态的耗散为零。p随全域节点数选择，上界膨胀不超过√2，不会随细化无界增长。MPI全局求和的切线包含在精确回调中；未冻结alpha的状态／几何导数。时间步谱半径同步采用新上界。
4. 全局几何入口先更新H、V的周期／极轴ghost，再构造坐标；物理径向端点的度量ghost采用线性常值延伸，保持有限，未改变任何物理节点的差分闭合行。法向时间导数由同一余因子的时间导数投影得到。
5. 从维护的非线性、几何和边界原函数在本机重新生成AD；未手工修改生成的导数代数。`Shared_GCL_Maps.f90`中仅维护差分／通信线性映射和光滑范数归约的精确切线。详细定义、恒等式及理论参考见`code/LASTFit_gcl_repair/GCL_ALGORITHM.md`。
6. 出口的ALE分支／目标使用归一化后的相对法向Mach，Euler特征向量保留物理速度；新时间余因子的xi分量非零时也一致。增加物理／相对Mach处于不同声速分支的两组定向检查，并在全部13组中验收；独立NS的完整特征矩阵实现相应修正。

没有通过减去参考残差、识别均匀状态后跳过更新或关闭全部耗散来获得自由来流结果。

## 2. Taylor及实际NS／LNS入口

沿用C01的原生Fortran／MPI测试：常规／三维极轴、1／2／4核、亚／超声速出口、一阶／五阶、等温／绝热壁面。对Q、H、V、联合方向、上游状态／随体时间导数分别取8个扰动幅值，共{t['native_taylor_evaluations']}次扰动、{t['direction_region_checks']}项方向／区域检查。预设误差区间和验收阈值未放宽。独立NS对照保留全局数组通量与边界实现，仅同步新度量入口和LF定义；还核对实际生产入口及LNS RHS／BC入口。

最初幅度的完整13组保留在`acceptance_gcl_03`：其中777项通过，极轴等温低速的1／2／4核壁面上游方向3项二阶余项在拟合端点已进入舍入噪声。另建`tests/native_taylor_resolved.f90`，只将上游状态和随体时间导数的测试种子统一放大10倍，再完整重跑13组；生产原函数、AD、基态、步长序列和验收阈值均不改。最终证据为`{taylor.name}`，不是把旧的未分辨斜率直接改标为通过。这个幅度仅用于Taylor方向分辨率，不修改生产epsilon或频率。

下表为联合方向的二阶余项斜率，完整E1/E2、各分量和区域见`taylor_orders.csv`。

| 测试 | 流场E2斜率 | 激波加速度E2斜率 | NS／原函数最大E0 RMS | LNS入口最大RMS差 |
|---|---:|---:|---:|---:|
{chr(10).join(joint)}

所有Taylor检查通过，最大NS／原函数E0 RMS为{max(r['production_E0_max'] for r in t['cases']):.3e}，最大LNS入口RMS差为{max(r['LNS_entry_max'] for r in t['cases']):.3e}。另外检查各组实际RK4调用后的有限状态与正密度／激波高度；这不替代长期稳定性验证。

## 3. 自由来流与网格验证

同族常规网格为13×9×12、25×17×24、49×33×48；极轴椭圆抛物面为12×9×12、24×17×24、48×33×48。静止／运动、1核／4核组合24组，另在最细三维运动网格减半时间步，共25组。仍使用与均匀流相容的开边界、周期／极轴延拓和无粘子系统；未施加与均匀流不相容的无滑移／RH条件。这里是合成几何诊断，不是论文生产HIFiRE流场。

均匀状态为ρ=1、速度(0.4,0.03,0.02)、p=1/(1.4×6²)。这里6为参考Mach尺度，不是把该状态声称为实际Mach 6生产工况。运动从t=0.17推进至0.171，主步长10⁻⁴、10步；减半步长5×10⁻⁵、20步。该隔离几何运动参数没有改动原论文的声波频率。

运动网格结果如下；旧漂移列为上一轮同一物理网格族的体积加权RMS，新漂移列为本轮最大绝对漂移。所有数值为无量纲。

| 模型 | 网格 | 旧漂移RMS | 新均匀流RHS RMS | 新时间GCL L∞ | 新推进漂移L∞ |
|---|---|---:|---:|---:|---:|
{chr(10).join(comparison)}

全25组最大均匀流RHS绝对值为{max_rhs:.3e}，最大时间GCL残差为{max_gcl:.3e}，最大短时推进漂移为{max_drift:.3e}。沿用绝对阈值RHS≤10⁻¹¹、GCL≤10⁻¹¹、漂移≤10⁻¹²，均通过。直角网格静止和运动对照也通过。

三个空间度量恒等式乘J后的最大RMS为{max_scl_rms:.3e}、最大绝对值为{max_scl:.3e}，原始数据全部保留。保守旋度／散度在精确算术下相消，浮点计算经高阶端点差分及J缩放后仍有舍入残差；不将这些数值强制写成零，也不从舍入残差拟合所谓截断误差阶数。空间度量的实际逼近误差另用下面的独立解析几何对照验证。

此外，单独以一阶迎风／二阶中心度量复跑两类运动粗网格的1／4核对照，共4组，使用同样阈值通过；最大均匀流RHS为{max(x['uniform_split_rhs']['max'] for x in first['cases']):.3e}，最大推进漂移为{max(x['integrated_uniform_drift']['max'] for x in first['cases']):.3e}。没有将五阶分支的结果直接当作一阶分支验证。

每次几何更新都检查物理节点Jacobian有限且为正。独立解析几何对照的体积／余因子误差及运动通量误差如下：

| 模型 | 档位 | 余因子相对RMS | 体积相对RMS | 网格运动通量误差RMS |
|---|---|---:|---:|---:|
{chr(10).join(geotable)}

| 模型 | 量 | 粗→中指数 | 中→细指数 |
|---|---|---:|---:|
{chr(10).join(order)}

这些误差以原始壁面、法向及H模式的解析导数独立计算，未用修复后的度量自比；三档全域RMS均下降。它们验证了保守度量逼近所给几何，不能代替流动解的网格收敛。

体积时间导数另与自动生成的方向导数比较：设置dR=w、dW=0，比较AD(V)与实现的Vt，物理尺度最大差为{max_vt:.3e}。原有h=10⁻⁴五点时间差分也完整保留为`volume_time_five_point_error`，其最大值为{max_fd:.3e}。高阶空间差分后的体积再做时间相减会放大舍入误差，因此主代数一致性检查使用独立生成的AD导数；未删除五点数据或将其改名冒充AD结果。

1／4核初始RHS及末状态漂移逐点比较的最大差为{max(x['max_abs'] for x in g['MPI_comparisons']):.3e}；减半时间步的漂移数组最大差为{g['time_step_half_comparison']['max_abs']:.3e}。Taylor的1／2／4核全局残差和JVP也通过原阈值核查，误差不由MPI分区控制。

另外在两类几何、1／4核调用实际`Calculate_TimeSteps`与`Calculate_CFL`，共4组谱半径／时间步入口检查通过：每方向谱半径不低于独立计算的对流声学下界，返回时间步满足全域`dt×max(Rds)=0.15`且各核一致。记录位于`results/CFL_contract`，不把这一检查当作长期CFL稳定性或性能结论。

## 4. 交付、复现与保留的边界

- 生产程序：`code/LASTFit_gcl_repair/build_gcl/SFSolver.exe`，SHA256为`{manifest['production_exe_sha256']}`。
- 原函数、生成AD、构建输入：`code/LASTFit_gcl_repair/src/`；生成元数据为`tools/ad_provenance.json`。生产编译、测试均启用边界检查／回溯，无生产优化性能结论。
- Taylor原始数据：`{taylor.relative_to(v4).as_posix()}`。
- 网格原始数据：`{grid.relative_to(v4).as_posix()}`；每案例含13个量×3个区域的39条指标、全局二进制、分区对照和解析几何误差。
- 开发中断／失败记录保留在acceptance_gcl_01、acceptance_gcl_02及C02_repair的相应目录；独立NS对照揭示的几何ghost刷新和ALE特征处理均已修复后全套重跑，旧记录未冒充验收。

频率输入、采样、旧后处理、23张原图及论文tex/PDF保持不动。本文档是代码验收报告；以后将方法改动和结果写进主稿时仍需按作者要求逐词句标红。

当前证明的范围是离散算子一致性、所测相容边界下的无粘自由来流保持及几何细化。全域LF可能改变耗散和MPI成本，原生产流场、壁压幅相、出口反射、时间精度、性能及真实HIFiRE网格仍需补算。非对称保守势、原有非SBP边界闭合和物理Q的RK推进不能据此写成已证明完全离散的全域积分守恒、熵稳定或所有WENO选项正确。

旧解析隐式几何导数及DPLUR近似矩阵路线也未重新推导／做生产收敛验收；本轮准确NS／LNS残差和切线由共享原函数定义，不能将其测试结果扩展为所有隐式预条件／求解分支均已验证。
'''
report_path=v4/'revision/GCL自由来流修复与重新验收报告.md'
report_path.write_text(report,encoding='utf-8')
status=f'''# 当前GCL修复状态

原始基准：dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13。13组Taylor、25组曲线网格和2组直角网格对照通过。当前生产程序：`build_gcl/SFSolver.exe`。

详见`../../revision/{report_path.name}`、`repair_manifest.json`和`GCL_ALGORITHM.md`。旧C01目录与结果未覆盖。原论文生产流场和幅相需在新格式上补算；频率与论文均未在本代码步骤修改。
'''
(root/'REPAIR_STATUS.md').write_text(status,encoding='utf-8')
(root/'README_REPAIR.md').write_text(status+'''
在Intel oneAPI环境运行`tools/build_windows.ps1 -BuildName 一个新目录`可完整构建。AD生成用`tools/regenerate_tangent.ps1`，直接维护当前原函数即可；不要运行C01的prepare_unified_source.py或integrate_shared_operator.py来覆盖新原函数。生成切线随包附带，正常编译不需要重新生成AD。

原生Taylor使用`tools/build_operator.ps1 -BuildName 构建目录 -Driver tests/native_taylor_resolved.f90`，然后`tools/run_native_suite.ps1 -BuildName 构建目录 -SuiteName 新结果名 -FixtureSource tests/native_taylor_resolved.f90 -UpstreamDirectionScale 10`；结果目录不可覆盖。`native_taylor.f90`是保留的原幅度对照，不能将其舍入受限结果冒充已分辨的二阶斜率。

几何／自由来流测试脚本位于v4/results/C02_repair/code。所有共用回调依赖已初始化的全局尺寸、模型、差分方案和MPI上下文。
''',encoding='utf-8')
p=root/'GCL_ALGORITHM.md';s=p.read_text(encoding='utf-8')
s=s.replace('以下是本实现的定义及待验证性质，不预先宣称测试通过。','以下为本实现的离散定义；实际验收结果和适用边界见本目录REPAIR_STATUS.md及其报告链接。')
p.write_text(s,encoding='utf-8')
entry='\n## GCL与自由来流修复重新验收（2026-11-25）\n\n13组Taylor、25组曲线网格与2组直角对照通过；当前代码为code/LASTFit_gcl_repair，见[报告](revision/'+report_path.name+')。旧C01及缺陷诊断保持对照，频率／旧图／论文未改，生产流场与幅相待在新格式上补算。\n'
p=v4/'README.md';s=p.read_text(encoding='utf-8')
if '## GCL与自由来流修复重新验收' not in s:p.write_text(s+entry,encoding='utf-8')
p=v4/'README.md';s=p.read_text(encoding='utf-8')
notice='> 当前代码版本：`code/LASTFit_gcl_repair/`。共享NS／AD、GCL／自由来流及几何细化验收已通过；详见[最新报告](revision/'+report_path.name+')和`code/CURRENT_CODE_VERSION.json`。论文生产流场、旧图及频率未在本代码步骤改动。\n\n'
if '> 当前代码版本：' not in s:p.write_text(notice+s,encoding='utf-8')
p=v4/'AGENTS.md';s=p.read_text(encoding='utf-8');lines=s.splitlines()
for i,line in enumerate(lines):
 if line.startswith('- 2026-11-25的C02旧版诊断'):
  lines[i]='- 2026-11-25旧C02缺陷测量保留在results/C02。用户随后已授权严格修复，最新代码为code/LASTFit_gcl_repair：13组Taylor／780项检查、25组曲线网格、2组直角对照、4组一阶自由来流和4组时间步入口检查通过。新结果在results/C02_repair及results/operator_taylor/acceptance_gcl_04，详见revision/GCL自由来流修复与重新验收报告.md。旧C01代码与结果不覆盖；生产流动、隐式迭代收敛、幅相／反射／性能仍待补算，不能据本次局部算子验证宣称全文返修完成。'
p.write_text('\n'.join(lines)+'\n',encoding='utf-8')
p=v4/'revision/需要补充计算算例清单.md';s=p.read_text(encoding='utf-8')
notice='\n> 后续GCL修复已完成本报告范围的13组Taylor、25组曲线网格和2组直角对照，当前代码为LASTFit_gcl_repair；见[GCL重新验收报告]('+report_path.name+')。下文保留各轮历史计划，不能将旧版“严格保持未通过”当作新版状态。生产补算、反射／幅相及性能等仍待完成。\n'
if '> 后续GCL修复已完成' not in s:p.write_text(s.replace('\n','\n'+notice,1),encoding='utf-8')
if 'C02_before_GCL_repair' not in delivery and 'C02' in delivery:delivery['C02_before_GCL_repair']=delivery['C02']
newstatus=dict(status='PASS',production_source='code/LASTFit_gcl_repair',main_cases=25,Cartesian_controls=2,first_order_controls=4,CFL_contracts=4,strict_free_stream_preservation='PASS',analytic_geometry_refinement='PASS',frequency_modified=False,report=str(report_path.relative_to(v4)),analysis=str((grid/'analysis.json').relative_to(v4)))
delivery['C02']=newstatus
(v4/'results/C02_repair/status.json').write_text(json.dumps(newstatus,ensure_ascii=False,indent=2),encoding='utf-8')
delivery.update(solver_repair_manifest='code/LASTFit_gcl_repair/repair_manifest.json',solver_test_report=str(report_path.relative_to(v4)),solver_native_suite=str(taylor.relative_to(v4)),solver_working_copy_status='PASS: shared NS/AD with conservative GCL geometry, smooth spatially frozen LF bound and ALE outlet; native Taylor and free-stream/geometry checks passed.',solver_execution_scope='Native shared NS/LNS operator, RK stage smoke, compatible-boundary inviscid free-stream, analytic geometry refinement and CFL entry checks; no converged production flow run.',GCL_validation_status='PASS',GCL_grid_suite=str(grid.relative_to(v4)),readiness='Native Taylor and GCL/free-stream/geometry refinement passed; production flow/reflection/phase/time/performance remain pending.')
(v4/'revision/delivery_manifest.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2),encoding='utf-8')
(v4/'code/CURRENT_CODE_VERSION.json').write_text(json.dumps(dict(path='LASTFit_gcl_repair',baseline=lock['commit'],report=str(report_path.relative_to(v4)),production_exe=manifest['production_build'],sha256=manifest['production_exe_sha256'],frequency_frozen=True),ensure_ascii=False,indent=2),encoding='utf-8')
package=v4/'code/LASTFit_dd59_GCL_FSP_repair_source.zip'
assert not package.exists(),'Do not overwrite an existing delivery archive'
with zipfile.ZipFile(package,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for folder in ['src','tools','tests']:
  for p in sorted((root/folder).rglob('*')):
   if p.is_file() and '__pycache__' not in p.parts and not p.name.endswith('~') and p.suffix!='.msg':z.write(p,Path('LASTFit_gcl_repair')/p.relative_to(root))
 for name in ['LICENSE','REPAIR_STATUS.md','README_REPAIR.md','GCL_ALGORITHM.md','repair_manifest.json','repair_vs_dd59.patch','patch_verification.json','integrity_verification.json']:
  z.write(root/name,Path('LASTFit_gcl_repair')/name)
 z.write(report_path,'LASTFit_gcl_repair/'+report_path.name)
 for p in sorted((v4/'results/C02_repair/code').glob('*')):
  if p.is_file():z.write(p,Path('grid_verification/C02_repair/code')/p.name)
 for name in ['protocol.json','affine_control_protocol.json','first_order_protocol.json']:
  z.write(v4/'results/C02_repair'/name,Path('grid_verification/C02_repair')/name)
 z.writestr('grid_verification/README.txt','Place C02_repair under the CPC v4 results folder, and LASTFit_gcl_repair under its code folder. The grid scripts use this documented sibling-folder layout. Raw data are retained in the original v4 results folder, not included in this source archive.\n')
with zipfile.ZipFile(package) as z:assert z.testzip() is None
(root/'source_package.json').write_text(json.dumps(dict(path=str(package),sha256=sha(package),bytes=package.stat().st_size),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='PASS',report=str(report_path),package=str(package),max_rhs=max_rhs,max_gcl=max_gcl,max_drift=max_drift),ensure_ascii=True))
