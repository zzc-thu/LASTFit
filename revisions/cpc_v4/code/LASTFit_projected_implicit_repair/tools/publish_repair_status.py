"""Refresh workspace status and package reviewed local source; no paper edits."""
from pathlib import Path
import json,hashlib,zipfile
root=Path(__file__).resolve().parents[1];v4=root.parents[1]
m=json.loads((root/'repair_manifest.json').read_text(encoding='utf-8'))
assert m['native_validation_status']=='PASS'
patch_verification=json.loads((root/'patch_verification.json').read_text(encoding='utf-8'))
assert patch_verification['status']=='PASS'
m['patch_verification']=patch_verification
(root/'repair_manifest.json').write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf-8')
report='revision/出口极轴修复与Taylor测试报告.md'
entry='\n\n## 出口／极轴修复与Taylor验收（2026-11-25）\n\n已仅以dd59ee8e59a3建立并修复 `code/LASTFit_repair/`，完成生产NS／LNS共享原函数及重新生成的AD切线接入。独立完整编译通过；13组原生Fortran／MPI验收、520次Taylor扰动计算和780项方向／区域检查通过，包含1／2／4核、亚／超声速出口、极轴偶／奇延拓、壁面投影、实际LNS入口及单步RK4调用。\n\n详细证据与边界见[修复与测试报告]('+report+')、[代码状态](code/LASTFit_repair/REPAIR_STATUS.md)及 `results/operator_taylor/acceptance_03/`。这不是生产网格收敛、反射率、时间精度或原图重算的验收。频率相关后处理、采样设置、既有数据和23张原图未改，主稿tex和PDF也未在本代码步骤改写。\n'
p=v4/'README.md';s=p.read_text(encoding='utf-8')
s=s.replace('未修改求解器，未启动补充CFD计算，23张引用图片及旧结果数值未重算。','代码现已完成下述出口／极轴修复及原生Taylor验收；尚未启动生产补算，23张引用图片及旧结果数值未重算。')
s=s.replace('之后建立独立的返修代码副本；当前尚未复制完整求解器','包含不可变dd59快照、独立LASTFit_repair修复代码与原生测试')
s=s.replace('补算输入、网格检查、原始结果和日志；当前未进行补算','输入与原始日志；operator_taylor含本轮原生算子测试，生产补算待开展')
if '## 出口／极轴修复与Taylor验收（2026-11-25）' not in s:s+=entry
p.write_text(s,encoding='utf-8')
p=v4/'AGENTS.md';s=p.read_text(encoding='utf-8')
s=s.replace('当前v4已完成首轮文本与公式修订；求解器、新计算及科学图片尚未修改，尚未完成审稿要求的全部验证，不是最终返修稿。','当前v4已完成首轮文本与公式修订，以及dd59基准的出口／极轴统一修复和13组原生Taylor验收；生产补算和原科学图片尚未重算，仍未完成审稿要求的全部验证，不是最终返修稿。修复状态见code/LASTFit_repair/REPAIR_STATUS.md。')
p.write_text(s,encoding='utf-8')
p=v4/'revision/出口极轴及生产输入量纲核查.md';s=p.read_text(encoding='utf-8')
notice='\n> 本文保留为修复前的静态审计记录；其中“未修改／未测试”为当时状态。2026-11-25后续已完成独立代码修复及原生Taylor验收，当前状态见[出口极轴修复与Taylor测试报告](出口极轴修复与Taylor测试报告.md)。频率项仍按作者安排冻结，仅保留正文解释。\n'
if '本文保留为修复前的静态审计记录' not in s:s=s.replace('\n', '\n'+notice,1)
p.write_text(s,encoding='utf-8')
p=v4/'revision/delivery_manifest.json';d=json.loads(p.read_text(encoding='utf-8-sig'))
d.update(solver_modified=True,solver_executed=True,production_solver_built=True,production_run_executed=False,solver_execution_scope='Native local operator, LNS entry and single RK4 stage diagnostics only; no production convergence run.',solver_working_copy_status='PASS: shared nonlinear/AD primal, outlet and polar branches integrated; native 13 cases / 520 Taylor perturbations / 780 direction-region checks passed.',solver_repair_manifest='code/LASTFit_repair/repair_manifest.json',solver_test_report=report,solver_native_suite='results/operator_taylor/acceptance_03',readiness='Working revision; local operator verification passed, remaining production/convergence/reflection evidence pending')
p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
(root/'README_REPAIR.md').write_text('''# dd59基准修复交付

先阅读 `REPAIR_STATUS.md` 和 `../../revision/出口极轴修复与Taylor测试报告.md`；源代码压缩包根目录也附有同名测试报告。

生产可执行文件：`build_repaired/SFSolver.exe`。源文件入口：`src/Makefile`。唯一耦合原函数：`src/Unified_Primal.f90`；生产适配层：`src/Shared_Production.f90`。AD由本地Tapenade生成，元数据：`tools/ad_provenance.json`。

旧CompleteFlux与LNS_shockBC源文件保留供对照，已从活动Makefile排除。不要通过通配符链接所有旧对象；随附构建脚本只链接Makefile声明的活动单元。

补丁已在独立dd59源文件副本中应用，并逐文件核对到当前源码哈希。为保留混合的原始换行约定，使用 `git -c core.autocrlf=false apply --whitespace=nowarn repair_vs_dd59.patch`；详情见 `patch_verification.json`。

共享差分和MPI回调依赖已初始化的SF_CFD_Global／MPI_Global上下文；直接调用显式原函数时，尺寸、模型及分区参数必须与该上下文一致。

在Intel oneAPI环境中先运行 `tools/build_windows.ps1 -BuildName build_repaired`，再运行 `tools/build_operator.ps1 -Driver tests/native_taylor.f90`，最后运行 `tools/run_native_suite.ps1 -SuiteName 一个新目录名`。用 `E:/Tools/Python312/python.exe -B -S tools/analyze_native_suite.py 新目录名` 核算误差。脚本不会覆盖已有测试目录。

`tools/regenerate_tangent.ps1` 使用v4顶层的本地Tapenade/JRE；准备原函数与生产接口的脚本读取相邻 `../LASTFit_dd59ee8e59a3_baseline/src`。若把本包移到别处，需恢复这个不可变基准快照及工具路径。随包的生成切线可以直接编译，不需要联网生成。

本包是源代码、测试与补丁，不含生产网格、长期结果或大型运行库。通过Taylor不能替代生产收敛、时间精度、反射率和性能验证。频率和已有科学图保持原样。
''',encoding='utf-8')
failure_notes={
 'acceptance_01':'Runner stopped before native execution because Windows PowerShell could not auto-load Get-FileHash; hashing was replaced by direct .NET SHA256.',
 'acceptance_02':'Native driver reached the LNS check with AnalysisType=1 allocation; required LNS perturbation arrays were not allocated. forrtl severe(157) access violation. Fixture initialization changed to AnalysisType=3, then the entire suite was rerun. PowerShell stderr handling was also replaced by separate asynchronous stdout/stderr capture.'}
for name,reason in failure_notes.items():
 p=v4/'results/operator_taylor'/name
 if p.exists():(p/'development_failure_note.json').write_text(json.dumps(dict(status='NOT_ACCEPTED',reason=reason,superseded_by='acceptance_03'),ensure_ascii=False,indent=2),encoding='utf-8')
package=v4/'code/LASTFit_dd59_outlet_pole_repair_source.zip'
with zipfile.ZipFile(package,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for folder in ['src','tools','tests']:
        for p in sorted((root/folder).rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:z.write(p,Path('LASTFit_repair')/p.relative_to(root))
    for name in ['LICENSE','REPAIR_STATUS.md','README_REPAIR.md','repair_manifest.json','repair_vs_dd59.patch','patch_verification.json']:
        z.write(root/name,Path('LASTFit_repair')/name)
    z.write(v4/report,'LASTFit_repair/出口极轴修复与Taylor测试报告.md')
with zipfile.ZipFile(package) as z:
    assert z.testzip() is None
package_record=dict(path=str(package),sha256=hashlib.sha256(package.read_bytes()).hexdigest(),bytes=package.stat().st_size,contents='Source, generated tangent, tests, tools, patch, provenance and verified report; no binaries or production case data')
(root/'source_package.json').write_text(json.dumps(package_record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(package_record,ensure_ascii=True))
