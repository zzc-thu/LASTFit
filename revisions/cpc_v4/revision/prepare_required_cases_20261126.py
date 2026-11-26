"""Prepare the reduced case set. No solver, MPI launcher or pilot is invoked."""
from pathlib import Path
import json,hashlib,shutil,sys,zipfile,math,csv
from datetime import datetime
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'tools'))
import case_tools as ct
P=R/'Long_Calculation_Cases/Required_20261126'
assert not P.exists(),'Keep the prepared package and any later run evidence'
P.mkdir()
BASE='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
repo=R/'code/LASTFit_portability_repair'
parent=R/'code/LASTFit_implicit_repair'
def write(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
source_manifest={p.relative_to(repo).as_posix():ct.sha(p) for p in (repo/'src').iterdir() if p.is_file()}
changes=[n for n,h in source_manifest.items() if ct.sha(parent/n)!=h]
assert set(changes)=={'src/Read_Para.f90','src/Makefile'}
assert ct.sha(repo/'build_clean/SFSolver.exe')=='f4d07fd5f080e68258711f17183ef85b92acf344b70a4a1c02e1202d64b26337'
assert json.loads((R/'results/portability_short_02/analysis.json').read_text())['status']=='PASS'
zsource=R/'code/LASTFit_dd59_portability_checked_source.zip'
def write_archive():
 with zipfile.ZipFile(zsource,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for sub in ['src','tools','tests']:
        for p in sorted((repo/sub).rglob('*')):
            if p.is_file() and (sub=='src' or p.suffix.lower() in ['.f90','.py','.ps1','.json','.md','.txt','.sh'] or p.name=='Makefile'):
                if p.relative_to(repo).as_posix()=='tests/production_probe.f90':continue
                z.write(p,p.relative_to(repo).as_posix())
    z.write(R/'tools/production_probe.f90','tests/production_probe.f90')
    z.write(R/'tools/native_read_para_contract.f90','tests/native_read_para_contract.f90')
    z.write(repo/'portability_parent.json','portability_parent.json')
    z.write(R/'code/LASTFit_dd59ee8e59a3_baseline/LICENSE','LICENSE')
    z.write(R/'code/baseline_lock.json','provenance/baseline_lock.json')
    z.write(R/'results/portability_short_02/analysis.json','provenance/input_interface_validation.json')
    z.writestr('provenance/source_manifest.json',json.dumps(source_manifest,indent=2))
if not zsource.exists():write_archive()
with zipfile.ZipFile(zsource) as z:
    assert all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in source_manifest.items())

cases=[]
base=R/'code/LASTFit_dd59ee8e59a3_baseline/example'
def add(cid,title,source,mods,reviews,parent_case=None,warm=None,notes='',analysis=None):
    folder=P/cid;folder.mkdir()
    for sub in ['bin','tools','provenance','reference','checks']+ct.DIRS:(folder/sub).mkdir(exist_ok=True)
    text=source.read_text(encoding='utf-8')
    for k,v in mods.items():text=ct.edit(text,k,v)
    text='! CPC v4 reduced verification design; NOT a recovered historical production input.\n'+text
    (folder/'Config.cfg').write_text(text,encoding='ascii')
    cfg=ct.config(folder/'Config.cfg')
    shutil.copy2(source,folder/'provenance/Config.source.cfg')
    shutil.copy2(zsource,folder/'source.zip')
    for name in ['SFSolver.exe','production_probe.exe']:shutil.copy2(repo/'build_clean'/name,folder/'bin'/name)
    for name in ['case_tools.py','production_probe.f90','extract_case_observables.py']:shutil.copy2(R/'tools'/name,folder/'tools'/name)
    shutil.copy2(R/'revision/pointwise_plot_style.py',folder/'tools/pointwise_plot_style.py')
    shutil.copy2(R/'tools/run_long_case.ps1',folder/'run_case.ps1')
    (folder/'launch_case.cmd').write_text('@echo off\ncall "C:\\Program Files (x86)\\Intel\\oneAPI\\setvars.bat" intel64 vs2022 >nul\nif errorlevel 1 exit /b %errorlevel%\npowershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_case.ps1" %*\n',encoding='ascii')
    # Rebuild without mutating the frozen binaries or reapplying old MPI patches.
    (folder/'tools/rebuild.ps1').write_text('''$ErrorActionPreference='Stop'
$caseDir=Split-Path -Parent $PSScriptRoot
$target=Join-Path $caseDir 'rebuild_source'
if(Test-Path -LiteralPath $target){throw 'Preserve existing build; use another case copy'}
Expand-Archive -LiteralPath (Join-Path $caseDir 'source.zip') -DestinationPath $target
& (Join-Path $target 'tools/build_windows.ps1') -BuildName build_checked
if($LASTEXITCODE -ne 0){throw 'Checked solver build failed'}
& (Join-Path $target 'tools/link_native_driver.ps1') -Driver 'tests/production_probe.f90' -BuildName build_checked -ExeName production_probe.exe
Write-Output 'Independent checked build complete. Frozen bin/ was not replaced. Verify exact state/RHS before adopting an optimized build.'
''',encoding='utf-8')
    (folder/'tools/prepare_linux_source.py').write_text('''from pathlib import Path
import zipfile
r=Path(__file__).resolve().parents[1];out=r/'rebuild_source_linux'
assert not out.exists(),'Preserve existing build'
with zipfile.ZipFile(r/'source.zip') as z:
    assert all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in z.namelist())
    z.extractall(out)
print('Source extracted unchanged. MPI interface repair is already present. Linux compilation is not validated.')
''',encoding='utf-8')
    (folder/'tools/build_linux.sh').write_text('''#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
python3 tools/prepare_linux_source.py
cd rebuild_source_linux/src
make -j1 FC="${MPIFC:-mpifort}" FFLAGS="${FFLAGS:--O3 -cpp -ffree-line-length-0 -fcray-pointer}" LIBS="${LIBS:--llapack -lblas}"
echo 'Independent Linux build only; target-MPI physics/precision checks remain required. Frozen bin/ is unchanged.'
''',encoding='utf-8')
    holds=['长算按作者要求未启动；先核验本case网格/资源和真实RHS，完成短先导后再解除运行门槛。']
    if parent_case:holds.append('共同基流须按真实RHS/激波速度及加速度和迭代误差预算验收；旧场不能直接作已接受基流。')
    if int(cfg['analysistype']) in [2,3]:holds.append('候选dt/4周期窗口尚未作本基流生产验收；需成对冻结步长、采样和相同物理窗口；不预设已周期化。')
    meta=dict(case_id=cid,title=title,baseline=BASE,review_ids=reviews,task_ids=reviews,
      grid=[int(cfg[k]) for k in ['nx','ny','nz']],ranks=int(cfg['npx0']*cfg['npz0']),
      baseflow_case=parent_case,optional=False,status='not_run',production_result_exists=False,
      requires_pilot=True,hard_holds=holds,notes=notes,config_source=str(source.relative_to(R)),
      source_config_sha256=ct.sha(source),source_zip_sha256=ct.sha(folder/'source.zip'),
      solver_sha256=ct.sha(folder/'bin/SFSolver.exe'),probe_sha256=ct.sha(folder/'bin/production_probe.exe'),
      math_parent='LASTFit_implicit_repair; only Read_Para and Makefile differ in production sources',
      checked_build_not_performance=True,frequency_policy='Historical forcing inputs, archived frames and FFT remain unchanged.',
      owned_domain_probe_scope='Physical Q/RHS/J/shock quantities; unused exterior Q nonfinite count is reported separately')
    if warm:
        files={}
        for p in sorted(warm.glob('SF_Results*.*sfg')):
            for sub in ['warm_start','RESU']:
                (folder/sub).mkdir(exist_ok=True);shutil.copy2(p,folder/sub/p.name)
            files[p.name]=ct.sha(p)
        assert len(files)==meta['ranks']*2
        write(folder/'provenance/warm_start_NOT_accepted.json',dict(source=str(warm),files=files,status='initial_guess_only',
          source_parameters=ct.config(warm.parent/'Config.cfg'),target_parameters=cfg,
          boundary_projection_and_current_RHS_convergence_required=True))
        meta['warm_start_staged_in_RESU']=True
    write(folder/'case.json',meta)
    acc=json.loads((R/'Long_Calculation_Cases/L04_parabola_baseflow/baseflow_acceptance.example.json').read_text())
    acc['note']='Initial targets only; establish actual iteration-error budget against the smallest perturbation. NOT acceptance.'
    write(folder/'baseflow_acceptance.example.json',acc)
    write(folder/'pilot_acceptance.example.json',dict(status='UNREVIEWED',config_sha256=ct.sha(folder/'Config.cfg'),stability_reviewed=False,resources_reviewed=False,evidence_file='checks/pilot/run_record.json',evidence_sha256='NOT_RUN'))
    spec=dict(review_ids=reviews,observables=['owned conservative RHS','shock H/V/acceleration','wall pressure/temperature','wall-normal profiles','physical station coordinates','native checkpoint SHA256','physical timestamps','wall seconds and total-job memory on target platform'],
      baseflow_rule='NS minus its accepted same-grid baseflow; LNS uses exactly that checkpoint. Do not infer acceptance from small old shock velocity.',
      frequency_policy='Do not modify old input frequencies, frame histories or FFT.',plot_style='Times New Roman; identical final-size ticks/labels/lines; italic variables, upright units.')
    if analysis:spec.update(analysis)
    write(folder/'analysis_spec.json',spec)
    readme=f'''# {cid}：{title}

状态：**未启动；静态准备，非已完成结果。** 唯一代码基准 `{BASE}`。

- 网格：{' × '.join(map(str,meta['grid']))}；MPI：{meta['ranks']} ranks。
- 共同基流依赖：`{parent_case or '无；本目录求稳态基流'}`。
- 审稿对应：{', '.join(reviews)}。
- {notes}

## 文件与执行

本目录独立包含Config、原配置、修复源包、Windows检查版求解器/物理域零步检查器、运行/重启验收脚本和分析约定。若有warm_start，它只作未收敛初值，已原样复制到RESU，不产生accepted_baseflow.json。子响应目录不预装旧基流。

`launch_case.cmd -Action Verify` 只校验文件；`Prepare` 只在父目录有真实基流验收后传递文件。`Preflight`/`Pilot`/`Run` 会运行原生程序，本轮均不调用。所有case的Run仍被hard_holds及基流/先导验收门槛阻止。

有兼容Intel运行环境时可直接使用bin；在别的平台用source.zip独立构建，Windows见tools/rebuild.ps1，Linux见tools/build_linux.sh（Linux目标未原生验收）。独立构建不会自动替换冻结bin。优化构建须另记哈希并先核对物理解与RHS，才能用于性能结论。

详细输出、站位、窗口和验收见analysis_spec.json。填充example JSON不等于真实验收。运行前成对更新输入、门槛和files.sha256.json；不要只改NS或LNS一侧。
'''
    (folder/'README_中文.md').write_text(readme,encoding='utf-8')
    write(folder/'files.sha256.json',{p.relative_to(folder).as_posix():ct.sha(p) for p in sorted(folder.rglob('*')) if p.is_file() and p.name!='files.sha256.json'})
    cases.append(meta)

for level in [1,2,3]:
    src=R/f'Long_Calculation_Cases/L02_cylinder_L{level}_GMRES/Config.cfg'
    add(f'A0{level}_cylinder_G{level}',f'圆柱三网格 G{level} 稳态',src,
        {'IF_Continue_Calculate':int(level==2),'Select_Kind_Solver':3,'TotalTimeSteps':5000001}|({'npx0':4,'npz0':2} if level==2 else {}),['R1.2'],
        warm=base/'circular_cylinder/restart' if level==2 else None,
        notes='唯一空间收敛家族；表面/法向区间数逐层加倍，span维保留均匀周期20点。中网格旧场仅作续算初值。',
        analysis=dict(grid_convergence='Compare pressure, temperature and shock displacement on common physical coordinates; report iteration error separately. Cylinder radius is length scale.'))

par=R/'inputs/paired_parabola_compact/NS/Config.cfg'
add('B01_parabola_baseflow','紧凑抛物前缘共同基流',par,
    {'AnalysisType':1,'IF_Continue_Calculate':1,'Select_Kind_Solver':3,'IF_FixedDeltaTime':0,'TotalTimeSteps':5000001},
    ['R1.1a','R1.1c','R1.1e'],warm=base/'parabolic_lns/restart',notes='81×51×8，1 rank；旧完整重启只作初值，不使用181×161×8全尺寸重算设计。')
N=2**21;period=2*math.pi/(15*(1+1/15));dt=period/N
bound=ct.metrics(R/'results/long_case_pack_short_checks/compact_restart_np1/probe_metrics.csv')['cfl_start_dt_bound']
assert dt<.5*bound
common={'IF_Continue_LNS':0,'IF_FixedDeltaTime':1,'FixedDeltaTime':dt,'LNS_dt':dt,'TotalTimeSteps':4*N,'LNS_STEPS_MAX':4*N,
        'StepsWriteData':N//128,'StepsOutputScreen':N//16,'Select_Kind_Solver':1}
spec=dict(stations_shifted_wall_x=[-.70,-.33],station_rule='Use wall XYZ and documented nose shift; locate both stations by physical-coordinate interpolation, not i.',
          period=period,candidate_dt=dt,dt_basis='Below half the existing same-grid old-state native initial CFL bound; must recheck after current baseflow convergence.',
          candidate_duration=4*period,window='Initially 0 to 4 forcing periods; finite-time comparison, NOT an asserted periodic window. Extend the entire matched group only if the required signal/window is not resolved.',
          amplitude_rule='NS epsilon=5e-4,2.5e-4,1.25e-4; scale the single LNS response linearly. Compare total NS-minus-baseflow to LNS on the moving-grid/physical-coordinate convention, with shock H/V retained.',
          metrics=['two-station time-domain error and phase','flow/shock difference versus epsilon','absolute and epsilon-normalized differences','baseflow and temporal error budgets','elapsed cost per physical period'])
for num,eps in [(2,5e-4),(3,2.5e-4),(4,1.25e-4)]:
    add(f'B0{num}_parabola_NS_eps{eps:.2e}'.replace('+',''),f'抛物前缘 NS ε={eps:g}',par,
        common|{'AnalysisType':2,'IF_Continue_Calculate':1,'epsilon':eps},['R1.1a','R1.1c','R1.1e'],
        parent_case='B01_parabola_baseflow',notes='共用一次已验收基流和一份LNS；本轮未作任何时间推进。候选4周期只作有限时间匹配，不先声称周期化。',analysis=spec)
add('B05_parabola_LNS','抛物前缘 LNS 参考响应',par,common|{'AnalysisType':3,'IF_Continue_Calculate':0,'epsilon':5e-4},
    ['R1.1a','R1.1c','R1.1e'],parent_case='B01_parabola_baseflow',notes='仅算一个LNS参考幅值，其余幅值线性缩放；网格、基流及输出时刻与三个NS相同。',analysis=spec)

cone=base/'blunt_cone_aoa1/Config.cfg'
add('C01_cone3D_baseflow','攻角1°钝锥三维共同基流',cone,
    {'IF_Continue_Calculate':1,'Select_Kind_Solver':3,'TotalTimeSteps':5000001},['R1.1g'],
    warm=base/'blunt_cone_aoa1/restart',notes='120×151×40，8 ranks，AoA=1°；选择已存在完全匹配网格的重启作续算初值，避免另造全尺寸HIFiRE基流。该例为新增验证，不替换原论文钝锥生产数据。')
cp=2*math.pi/(15*(1+1/6));cdt=cp/N
cspec=dict(candidate_period=cp,candidate_dt=cdt,dt_basis='Provisional paired input only; native bound on accepted baseflow and short-time error/resource checks remain required.',
   candidate_duration=4*cp,window='Finite-time 0 to 4 forcing periods. Observe near-nose/forebody stations only after the signal has arrived; no downstream periodicity claim.',
   stations_x_over_R=[.5,1.0],meridians='At least four regular circumferential meridians, excluding the degenerate polar point; retain all 3 velocity/coordinate perturbations and H/V.',
   evidence='Show non-axisymmetric base flow and circumferentially varying NS/LNS pressure/temperature/shock responses on identical physical stations.',
   conditional='If propagation/window checks fail, extend both NS and LNS together before interpreting downstream/harmonic results.')
ccommon={'IF_Continue_LNS':0,'IF_FixedDeltaTime':1,'FixedDeltaTime':cdt,'LNS_dt':cdt,'TotalTimeSteps':4*N,'LNS_STEPS_MAX':4*N,
         'StepsWriteData':N//128,'StepsOutputScreen':N//16,'Select_Kind_Solver':1,'epsilon':5e-4}
for ident,mode in [('C02_cone3D_NS',2),('C03_cone3D_LNS',3)]:
    add(ident,'有攻角钝锥三维 '+('NS' if mode==2 else 'LNS'),cone,
        ccommon|{'AnalysisType':mode,'IF_Continue_Calculate':int(mode==2)},['R1.1g'],
        parent_case='C01_cone3D_baseflow',notes='只做一组真实三维成对响应；不新增E-2/E-3、不另起HIFiRE三档步长。候选dt/窗口仍需验收。',analysis=cspec)

assert len(cases)==11
write(P/'cases_manifest.json',dict(updated=datetime.now().astimezone().isoformat(timespec='seconds'),baseline=BASE,case_count=11,
   production_runs_launched=False,source_archive_sha256=ct.sha(zsource),cases=cases,
   checked_input_interface='39 input-only checks PASS; mathematical source matches accepted implicit/time repair except build/input interface',
   conditional_not_staged=['outlet old-target physical-effect control after actual branch assessment','time-step-halving only if needed by measured error','extra full steady cost comparison only if claimed and historical timing insufficient']))
with (P/'case索引.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['case','目的','网格','ranks','共同基流','状态'])
    for c in cases:w.writerow([c['case_id'],c['title'],'×'.join(map(str,c['grid'])),c['ranks'],c['baseflow_case'] or '独立稳态','未启动'])
(P/'README_先读.md').write_text('''# 当前必要补算包：11个case，均未启动

这是原33目录计划缩减后的当前入口。每个case独立包含输入、原配置、修复源代码、Windows检查版求解器/零步检查器、构建及运行/验收脚本。没有批量自动运行脚本。旧33目录保留为历史备选，不按旧顺序执行。

## 顺序与目的

1. A01/A02/A03：只选圆柱一组三网格，51×31×20、101×61×20、201×121×20。A02利用旧场作初值；温度舍入参数差异已记录，统一使用本组Config物理参数。回答R1.2，不再另做钝锥三网格。
2. B01：81×51×8抛物前缘共同基流，利用旧完整重启续算。通过真实RHS/激波量及迭代误差预算后，再向B02/B03/B04/B05传递同一份基流。三个NS幅值与一份LNS同时解决两站位误差和三幅值标度；不为每个幅值另求基流。
3. C01：已有120×151×40、攻角1°钝锥重启续算基流；验收后供C02 NS和C03 LNS。它是真实非轴对称三维例，包含极轴路线；不另算全尺寸HIFiRE。

## 候选时间控制与门槛

B组候选dt按同网格已有原生CFL上界的半界以下选取；C组候选dt仍待其验收基流检查。两组均暂设每周期2^21步、128输出间隔、4个输入强迫周期，作为有限时间成对比较设计。它们不是已验证的最优步长或周期窗口；若误差/信号到达检查不通过，整组成对修改并重新记录哈希，不能只改一侧。

所有Run均有未解除的hard_holds、真实基流和先导验收门槛。warm_start/及稳态父case的RESU只是旧初值，不是accepted_baseflow。响应目录RESU保持空，直至父基流验收；不伪造接受证书。本轮只静态校验文件与脚本，没有调用MPI、Preflight、Pilot或Run。

Windows使用兼容Intel运行环境；源码可独立重建，Linux目标尚未原生验收。当前/Od检查二进制不能作性能结论。优化构建和总MPI作业内存须目标平台验证；墙钟与每周期成本随B/C记录，固定工作量扩展性另外短测。

## 条件项不预设长算目录

出口影响（R1.6）仍须先做实际分支/旧新目标短诊断，影响非零且不能忽略时再增加一个旧目标对照，复用本包的新目标结果。dt/2、dt/4和额外全收敛计时仅按证据触发，不预先再展开成十几个必跑目录。历史频率、旧帧和FFT不改。
''',encoding='utf-8')
print(json.dumps(dict(case_count=11,folder=str(P),no_solver_started=True),ensure_ascii=False))
