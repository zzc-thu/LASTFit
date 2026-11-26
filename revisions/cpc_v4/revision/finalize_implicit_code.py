from pathlib import Path
import hashlib,json,re,subprocess,zipfile
R=Path(__file__).resolve().parents[1];repo=R/'code/LASTFit_implicit_repair'
base=R/'code/LASTFit_dd59ee8e59a3_baseline';parent=R/'code/LASTFit_gcl_repair'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
I=json.loads((R/'results/implicit_native/acceptance_01/analysis.json').read_text(encoding='utf-8'))
T=json.loads((R/'results/operator_taylor/acceptance_implicit_01/analysis.json').read_text(encoding='utf-8'))
P=json.loads((R/'results/production_preflight/coarse_03/analysis.json').read_text(encoding='utf-8'))
assert I['status']==T['status']==P['status']=='PASS'
guards=json.loads((R/'results/implicit_native/runtime_guards_01/analysis.json').read_text(encoding='utf-8-sig'))
assert len(guards)==3 and all(g['passed'] for g in guards)
lock=json.loads((R/'code/baseline_lock.json').read_text(encoding='utf-8'))
assert len(lock['files'])==389
for item in lock['files']:assert sha(base/item['path'])==item['sha256'],item['path']
pr=json.loads((repo/'parent_revision.json').read_text(encoding='utf-8'))
for key,value in pr['parent_source_hashes'].items():assert sha(parent/key)==value,key
metadata=json.loads((R/'results/operator_taylor/acceptance_implicit_01/suite_metadata.json').read_text(encoding='utf-8-sig'))
exceptions=[]
for key,value in metadata['source_sha256'].items():
    rel=key.replace('\\','/')
    if sha(repo/rel)!=value:exceptions.append(rel)
assert sorted(exceptions)==['src/Initial_Grid.f90','src/Module_LNS.f90','tests/native_case_preflight.f90'],exceptions
temporal=json.loads((R/'results/temporal_native/acceptance_time_01/analysis.json').read_text(encoding='utf-8'))
spot=json.loads((R/'results/operator_taylor/acceptance_time_spot_01/analysis.json').read_text(encoding='utf-8'))
assert temporal['status']==spot['status']=='PASS'
for name in ['LNS_Solver_RHS','LNS_BC_update']:
    now=re.search(r'(?im)^  subroutine '+name+r'\b.*?^  end subroutine '+name,(repo/'src/Module_LNS.f90').read_text(encoding='utf-8'),re.S|re.M).group()
    assert now==(R/'revision/history/pre_time_fix_source'/(name+'.txt')).read_text(encoding='utf-8'),name
active=['Unified_Primal.f90' ,'Unified_Primal_d.f90','Shared_GCL.f90','Shared_GCL_d.f90',
        'Shared_GCL_Maps.f90','Shared_Linear_Maps.f90','Shared_Boundary.f90','Shared_Boundary_d.f90']
assert all(sha(repo/'src'/name)==sha(parent/'src'/name) for name in active)
result=subprocess.run([str(Path('E:/Tools/Python312/python.exe')),'-B','-S',str(repo/'tools/prepare_patch.py')],capture_output=True,text=True)
assert result.returncode==0,result.stdout+result.stderr
patch=json.loads((repo/'patch_inputs.json').read_text(encoding='utf-8'))
manifest=dict(baseline=pr['baseline'],baseline_files_verified=389,parent_GCL_sources_unchanged=True,
 changes=patch['changes'],production_exe='build_clean/SFSolver.exe',production_exe_sha256=sha(repo/'build_clean/SFSolver.exe'),
 native_implicit=dict(status=I['status'],configurations=len(I['cases']),diagnostic_records=I['diagnostic_records'],numeric_threshold_checks=I['numeric_threshold_checks'],MPI_comparisons=len(I['MPI_comparisons'])),
 Taylor=dict(status=T['status'],cases=T['native_cases'],direction_region_checks=T['direction_region_checks']),
 geometry_preflight=dict(status=P['status'],cases=len(P['cases']),steps=0,MPI_field_comparisons=68),runtime_option_guards=guards,
 initializer_repaired_after_Taylor=True,post_Taylor_source_exceptions=exceptions,shared_operator_hashes_unchanged=True,
 frequency_changed=False,original_figures_changed=False,production_baseflow_convergence_verified=False,production_performance_verified=False,
 temporal_native=temporal,Taylor_after_time_fix=dict(status=spot['status'],cases=spot['native_cases'],direction_region_checks=spot['direction_region_checks']),LNS_RHS_and_BC_adapter_bodies_unchanged=True,report='revision/隐式路线修复与生产准备报告.md')
(repo/'repair_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
result=subprocess.run([str(Path('E:/Tools/Python312/python.exe')),'-B','-S',str(repo/'tools/check_patch.py')],capture_output=True,text=True,encoding='utf-8',errors='replace')
assert result.returncode==0,result.stdout+result.stderr
objects={p.name:sha(p) for p in (repo/'build_clean').glob('*.obj')}
(repo/'build_clean/final_object_hashes.json').write_text(json.dumps(objects,indent=2),encoding='utf-8')
native_max={k:max(c['values'][k] for c in I['cases']) for k in I['cases'][0]['values']}
summary=dict(maxima=native_max,maximum_implicit_MPI_relative=max(v['relative'] for v in I['MPI_comparisons']),
 maximum_preflight_MPI_relative=P['maximum_scaled_MPI_difference'],code_source_changes=len(patch['changes']),
 source_files=[c['path'] for c in patch['changes']])
(repo/'short_validation_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
status='''# 当前候选代码状态

基准dd59ee8e59a3；继承并核验LASTFit_gcl_repair，独立修复目录LASTFit_implicit_repair。

已完成：MPI本地Krylov向量长度；正确残差归一化和真残差验收的重启GMRES；共享AD矩阵乘积；零右端／Krylov闭合／预算耗尽；DPLUR近似系数准备与共享物理度量恢复；未实现多重网格及未接入GMRES预条件的明确拒绝；奇偶球头点数分布越界和二维挤出坐标ghost修复。

验收：13组原生隐式、12组MPI数组对比；完整13组Taylor／780方向区域检查；4种真实几何的1／4核共8个零步初始化及68字段比较。具体数值、源码哈希与范围见repair_manifest.json及revision报告。

初始化修复晚于完整Taylor，改动文件为Initial_Grid.f90和独立零步驱动；实际共享原函数、几何原函数与生成切线逐文件哈希与Taylor／上一轮GCL代码一致。初始化改动以实际网格生成器零步试验独立覆盖，不冒称Taylor使用了真实生产几何。

另完成：RK4起步、AB4强迫历史与H′推进一致、全部扰动分支赋值、XYZ同步和续算契约；4组时间短测及2组当前构建Taylor抽检通过。时间短测的解析振子阶不等于实际CFD时间收敛。

仍未验收：真实生产基流收敛、粘性流场网格阶、时间／幅值／反射敏感性、三维LNS响应、性能。DPLUR矩阵仍是近似导数，GMRES当前无预条件；多重网格未实现。不能将短测试写成大CFL长期稳定或全部隐式矩阵已精确线性化。

旧输入、频率、采样、后处理与23张原图未改。新设计的生产输入尚未启动推进。
'''
(repo/'REPAIR_STATUS.md').write_text(status,encoding='utf-8')
(repo/'README_REPAIR.md').write_text(status+'''
## 本机复现入口

先加载Intel oneAPI的setvars.bat（intel64／vs2022），从本目录运行下列PowerShell脚本；选择新的SuiteName，勿覆盖已验收结果。

1. `tools/build_implicit.ps1 -CleanBuild -BuildName build_clean`：按Makefile依赖顺序构建全部43单元。`/Od`和边界检查不是性能构建。
2. `tools/link_native_driver.ps1 -Driver tests/native_implicit.f90 -ExeName implicit_test.exe`，然后`tools/run_implicit_suite.ps1 -SuiteName reproduce_01`；Python运行`tools/analyze_implicit_suite.py reproduce_01`。
3. `tools/build_operator.ps1 -Driver tests/native_taylor_resolved.f90 -BuildName build_clean -FrozenProductionObjects`，再运行`tools/run_native_suite.ps1 -SuiteName reproduce_01 -BuildName build_clean -FixtureSource tests/native_taylor_resolved.f90 -UpstreamDirectionScale 10`；Python运行`tools/analyze_native_suite.py reproduce_01`。
4. `tools/link_native_driver.ps1 -Driver tests/native_case_preflight.f90 -ExeName case_preflight.exe`。在解压根目录运行`revision/run_extended_preflight.ps1 -SuiteName reproduce_01`和Python `revision/analyze_case_preflight.py reproduce_01`。
5. `tools/link_native_driver.ps1 -Driver tests/native_temporal.f90 -ExeName temporal_test.exe`，然后`tools/run_temporal_suite.ps1 -SuiteName reproduce_01`；Python运行`tools/analyze_temporal_suite.py reproduce_01`。此项包含解析强迫／振子和真实耦合起步短检查，不启动生产非定常运行。

TAPENADE生成源已随包提供；需要再生成时仅使用`tools/regenerate_tangent.ps1`及其记录的工具。历史一次性脚本如prepare_unified_source、integrate_shared_operator、implement_gcl等保留供审计，不要重跑覆盖维护中的源码。

初始化修复的本轮增量构建日志入口为`tools/rebuild_grid_entry.ps1`。代码包不含旧生产重启、论文原图和完整Git基准；需要独立应用补丁时，先获取指定完整提交。
''',encoding='utf-8')
files=[]
for folder in ['src','tests','tools']:
    files += [p for p in (repo/folder).rglob('*') if p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts]
files += [repo/name for name in ['LICENSE','GCL_ALGORITHM.md','README_REPAIR.md','REPAIR_STATUS.md','repair_manifest.json','repair_vs_dd59.patch','patch_verification.json','parent_revision.json','short_validation_summary.json']]
dest=R/'code/LASTFit_dd59_implicit_repair_source.zip'
with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files:z.write(p,'code/LASTFit_implicit_repair/'+p.relative_to(repo).as_posix())
    for p in (R/'inputs/production_designs_v4').rglob('*'):
        if p.is_file():z.write(p,p.relative_to(R).as_posix())
    for name,source in [('parabola','parabolic_nonlinear'),('hifire_compact','hifire5_acoustic')]:
        z.write(base/'example'/source/'Config.cfg',f'inputs/preflight_reference/{name}/Config.cfg')
    for name in ['run_extended_preflight.ps1','run_solver_option_guards.ps1','analyze_case_preflight.py',
                 '长时间计算任务清单.md','隐式路线修复与生产准备报告.md','LNS时间推进修复与短验证.md','final_text_audit.json','parabola_dimensional_reconstruction.json']:
        p=R/'revision'/name
        if p.exists():z.write(p,p.relative_to(R).as_posix())
    for p in (R/'results/C02_repair/code').rglob('*'):
        if p.is_file():z.write(p,'grid_verification/code/'+p.relative_to(R/'results/C02_repair/code').as_posix())
    for name in ['protocol.json','affine_control_protocol.json','first_order_protocol.json']:
        z.write(R/'results/C02_repair'/name,'grid_verification/'+name)
    for folder in ['results/implicit_native/acceptance_01','results/operator_taylor/acceptance_implicit_01','results/production_preflight/coarse_03','results/temporal_native/acceptance_time_01','results/operator_taylor/acceptance_time_spot_01']:
        for name in ['analysis.json','summary.csv','run_manifest.json','suite_metadata.json','run_records.json','taylor_orders.csv']:
            p=R/folder/name
            if p.exists():z.write(p,p.relative_to(R).as_posix())
    z.writestr('README_SOURCE_BUNDLE.txt','''The extraction root represents the v4 workspace layout.
Complete repaired source: code/LASTFit_implicit_repair/src
No original repository or earlier repair tree is overwritten.
Build with Intel Fortran/MPI setvars loaded:
  powershell -File code/LASTFit_implicit_repair/tools/build_implicit.ps1 -CleanBuild -BuildName build_clean
Native implicit/Taylor tools are under that tools directory. Configure their
driver build as documented in README_REPAIR.md and the revision report.
Physical zero-step preflight launcher: revision/run_extended_preflight.ps1
Fallback reference namelists are supplied under inputs/preflight_reference.
No production calculation is automatically started. New 3-level case inputs
are unvalidated designs until steady convergence and accuracy are established.
The patch targets immutable Git revision dd59ee8e59a3. Patch verification
requires a full checkout of that revision; it is not included in this bundle.
Generated tangent sources are supplied; regeneration requires the recorded
Tapenade/JRE tools. Frequency, legacy sampling and scientific images are frozen.
''')
with zipfile.ZipFile(dest) as z:assert z.testzip() is None
(repo/'source_package.json').write_text(json.dumps(dict(path=str(dest.relative_to(R)).replace('\\','/'),sha256=sha(dest),bytes=dest.stat().st_size),indent=2),encoding='utf-8')
previous=R/'code/CURRENT_CODE_VERSION.json'
backup=R/'revision/history/pre_implicit_paper/CURRENT_CODE_VERSION.json';backup.parent.mkdir(exist_ok=True,parents=True)
if not backup.exists():backup.write_bytes(previous.read_bytes())
previous.write_text(json.dumps(dict(path='LASTFit_implicit_repair',baseline=pr['baseline'],parent='LASTFit_gcl_repair',production_exe='build_clean/SFSolver.exe',sha256=manifest['production_exe_sha256'],frequency_frozen=True,production_ready=False,report=manifest['report']),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(source_changes=len(patch['changes']),source_zip_sha256=sha(dest),production_exe_sha256=manifest['production_exe_sha256'],post_Taylor_source_exceptions=exceptions),ensure_ascii=False))
