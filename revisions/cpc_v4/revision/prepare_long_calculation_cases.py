"""Assemble static long-run inputs; this script never launches a solver."""
from pathlib import Path
import argparse,hashlib,json,math,re,shutil,zipfile,csv,datetime
R=Path(__file__).resolve().parents[1]
BASE='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf-8')
def edit(s,k,v):
    out,n=re.subn(r'(?im)(^\s*'+re.escape(k)+r'\s*=\s*)[^,!\r\n]+',lambda m:m[1]+str(v),s)
    assert n==1,(k,n);return out
def parse(s):
    s='\n'.join(x.split('!',1)[0] for x in s.splitlines())
    return {k.lower():float(v.replace('d','e').replace('D','e')) for k,v in re.findall(r'(?im)^\s*(\w+)\s*=\s*([-+0-9.eEdD]+)',s)}
def source_archive(repo,dest):
    with zipfile.ZipFile(dest,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for sub in ['src','tools','tests']:
            for p in sorted((repo/sub).rglob('*')):
                if p.is_file() and p.suffix.lower() not in ['.obj','.exe','.mod'] and not p.name.endswith('~'):
                    z.write(p,p.relative_to(repo).as_posix())
        for p in repo.iterdir():
            if p.is_file() and (p.suffix.lower() in ['.md','.json','.patch'] or p.name=='LICENSE'):z.write(p,p.name)
        if not (repo/'LICENSE').exists():z.write(R/'code/LASTFit_dd59ee8e59a3_baseline/LICENSE','LICENSE')
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parabola-steps-per-period',type=int,default=65536)
    ap.add_argument('--parabola-periods',type=int,default=8)
    args=ap.parse_args();n=args.parabola_steps_per_period
    periods=args.parabola_periods
    assert periods>=4
    assert n>=65536 and n%512==0
    control_evidence=R/'results/operator_taylor/outlet_legacy_control_04/analysis.json'
    assert json.loads(control_evidence.read_text(encoding='utf-8'))['status']=='PASS','Legacy-target control not accepted'
    boundfile=R/'results/new_parabola_grid_zero_step/probe_metrics.csv'
    with boundfile.open() as f:initial={x['quantity']:float(x['value']) for x in csv.DictReader(f)}
    period=2*math.pi/(15*(1+1/15))
    initial_dt_bound=initial['cfl_start_dt_bound']
    n=max(n,2**math.ceil(math.log2(period/(.25*initial_dt_bound))))
    assert periods*n*4<=2147483647,'Time plan exceeds current signed-32-bit iteration counter; redesign before packaging'
    out=R/'Long_Calculation_Cases';assert not out.exists(),'Preserve existing case pack; do not regenerate over runs'
    out.mkdir();cases=[]
    repo=R/'code/LASTFit_implicit_repair';control=R/'code/LASTFit_outlet_control'
    zdefault=R/'tmp/long_cases_source_default.zip';zcontrol=R/'tmp/long_cases_source_outlet_control.zip'
    for p in [zdefault,zcontrol]:assert not p.exists(),'Keep generated source archive provenance'
    source_archive(repo,zdefault);source_archive(control,zcontrol)
    def add(ident,title,source,changes,task,review,parent=None,optional=False,holds=None,notes=''):
        s=source.read_text(encoding='utf-8')
        # Keep the source copy intact; the run config is a labelled new v4 design.
        for k,v in changes.items():s=edit(s,k,v)
        s='! CPC v4 NEW CONTROLLED RUN DESIGN, not an original production record.\n'+s
        c=parse(s);case=out/ident;case.mkdir()
        for sub in ['bin','tools','reference','provenance','INIT','RESU','RESU_STEADY','OUTPUT','TMP','LNSResults','CheckFiles']:(case/sub).mkdir()
        iscontrol=ident.startswith('L08_');sr=control if iscontrol else repo
        build=sr/('build_control' if iscontrol else 'build_clean')
        for name in ['SFSolver.exe','production_probe.exe']:shutil.copy2(build/name,case/'bin'/name)
        shutil.copy2(zcontrol if iscontrol else zdefault,case/'source.zip')
        shutil.copy2(source,case/'provenance/Config.source.cfg')
        for name in ['case_tools.py','production_probe.f90','extract_case_observables.py','prepare_linux_build.py','build_case_linux.sh']:
            shutil.copy2(R/'tools'/name,case/'tools'/name)
        shutil.copy2(R/'revision/pointwise_plot_style.py',case/'tools/pointwise_plot_style.py')
        shutil.copy2(R/'tools/run_long_case.ps1',case/'run_case.ps1')
        (case/'launch_case.cmd').write_text('''@echo off
call "C:\\Program Files (x86)\\Intel\\oneAPI\\setvars.bat" intel64 vs2022 >nul
if errorlevel 1 exit /b %errorlevel%
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_case.ps1" %*
''',encoding='ascii')
        (case/'Config.cfg').write_text(s,encoding='ascii')
        # The exact tested source snapshot and generated AD are already included.
        buildtext=(repo/'tools/build_implicit.ps1').read_text(encoding='utf-8')
        # Build separately; do not replace the tested executable automatically.
        release=buildtext.replace("'/Od'","'/O2'").replace(",'/check:bounds'",'')
        (case/'tools/build_release.ps1').write_text(release,encoding='utf-8')
        (case/'tools/rebuild.ps1').write_text('''param([switch]$Optimized)
$ErrorActionPreference='Stop'
$caseDir=Split-Path -Parent $PSScriptRoot
$target=Join-Path $caseDir 'rebuild_source'
if(Test-Path -LiteralPath $target){throw 'Preserve existing build; choose another case copy'}
Expand-Archive -LiteralPath (Join-Path $caseDir 'source.zip') -DestinationPath $target
Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'production_probe.f90') -Destination (Join-Path $target 'tests/production_probe.f90') -Force
if($Optimized){Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'build_release.ps1') -Destination (Join-Path $target 'tools/build_release.ps1'); & (Join-Path $target 'tools/build_release.ps1') -CleanBuild -BuildName build_release}
else{ & (Join-Path $target 'tools/build_implicit.ps1') -CleanBuild -BuildName build_checked }
Write-Output 'Rebuilt executable is in rebuild_source. It is NOT silently substituted for the frozen tested binary. Compare solutions/residuals and record its hash first.'
''',encoding='utf-8')
        cfgkeys=['modeltype','geometry_type','nx','ny','nz','nx_head','npx0','npz0','mach_ref','re_ref','te_ref','pr_ref','twall','gamma','k_infty','pert_type','epsilon','fixeddeltatime','lns_dt','analysistype','select_kind_solver']
        meta=dict(case_id=ident,title=title,task_ids=task,review_ids=review,baseline=BASE,
                  grid=[int(c[x]) for x in ['nx','ny','nz']],ranks=int(c['npx0']*c['npz0']),
                  baseflow_case=parent,optional=optional,status='not_run',production_result_exists=False,
                  config_source=str(source.relative_to(R)).replace('\\','/'),source_config_sha256=sha(source),
                  executable_kind='checked Intel Fortran/Intel MPI Windows build; not a performance measurement build',
                  legacy_pressure_target_control=iscontrol,parameters={x:c[x] for x in cfgkeys},
                  requires_pilot=True,hard_holds=holds or [],notes=notes,
                  frequency_policy='Original k, phase definitions, historical data, FFT and frame processing unchanged. New dt-refinement configs keep the same physical export times.',
                  preflight_status='not_run_at_this_grid',build_source_sha256=sha(case/'source.zip'))
        write(case/'case.json',meta)
        write(case/'pilot_acceptance.example.json',dict(status='UNREVIEWED',config_sha256=sha(case/'Config.cfg'),stability_reviewed=False,resources_reviewed=False,evidence_file='checks/pilot/run_record.json',evidence_sha256='FILL_FROM_REAL_FILE_AFTER_REVIEW'))
        write(case/'baseflow_acceptance.example.json',dict(production_flow_evidence_reviewed=False,grid_and_checkpoint_match_reviewed=False,iteration_error_budget_reviewed=False,
              saved_iteration=0,probe_metrics_file='checks/checkpoint_probe/probe_metrics.csv',scaled_rhs_tolerance=1e-10,shock_velocity_tolerance=1e-10,shock_acceleration_tolerance=1e-10,
              iteration_comparison_file='analysis/extra_iteration_comparison.csv',note='Recommended initial residual targets only; fix iteration-error budget from actual continuation and smallest perturbation. This file is NOT an accepted result.'))
        observable=['physical wall XYZ and pressure','shock position and wall-normal stand-off','station/profile coordinates and temperature','true conservative RHS components','shock H/V/acceleration','native checkpoint hashes','physical timestamps','wall time and sampled process-tree working sets']
        write(case/'analysis_spec.json',dict(task_ids=task,review_ids=review,observables=observable,
              comparisons='Use matched physical coordinates and timestamps. Grid norms require interpolation onto a declared common physical domain. Do not compare index i across different grids.',
              NS_LNS='Compare NS minus its accepted same-grid baseflow with LNS at common wall points; include H and V. At least two stations x_w ~ -0.70 and -0.33 for the parabola.',
              frequency_processing='Frozen. No peak-bin reselection or old time-axis change.',
              paper_style='Times New Roman, italic variables/upright units, shared pointwise_plot_style.py. New scientific plots require data and rendering QA.'))
        taskstr=', '.join(task);rev=', '.join(review)
        dep=parent or '无：从指定几何与激波初猜重新计算'
        holds_text='\n'.join('- '+v for v in meta['hard_holds']) or '无额外静态代码限制；仍须完成本网格预检、短先导和数值验收。'
        (case/'README_中文.md').write_text(f'''# {title}

任务：{taskstr}；对应审稿意见：{rev}。目录：`{ident}`。

本目录为新补算设计，尚未执行生产计算。不是已恢复的历史生产配置，也不是已经得到的计算结果。

- 网格：{meta['grid']}，MPI：{int(c['npx0'])}×{int(c['npz0'])}={meta['ranks']}。
- 基流依赖：`{dep}`。
- 精确代码基准：`{BASE}`；`source.zip` 保存所用修复源文件与生成的切线。
- 物理参数、原配置来源、改动后配置和文件校验分别见 `case.json`、`provenance/Config.source.cfg`、`Config.cfg`、`files.sha256.json`。
- {notes}

## 文件与运行顺序

1. 在安装了兼容 Intel Fortran/MPI/MKL 运行库的 Windows 计算环境中，使用 oneAPI 命令行。Python 3 只需标准库；现有 exe 不可直接在 Linux 运行。
2. `powershell -NoProfile -ExecutionPolicy Bypass -File ./run_case.ps1 -Action Verify`：只核验静态文件，不启动求解器。
3. 有基流依赖时，先在父 case 用实际残差和续算误差验收，生成 `accepted_baseflow.json`；再执行本目录 `-Action Prepare`。脚本会校验相同网格、物理参数、分区、可执行版本和每个重启文件，并复制到 `RESU/` 与 `RESU_STEADY/`。
4. `-Action Preflight`：实际网格/状态零步预检，输出正性、真实 RHS、激波量及初始 CFL 步长界。大网格在目标机器运行，不在本次本机自动执行。
5. `-Action Pilot -PilotSteps 200 -PilotMaxSeconds 300`：受时长限制的独立短先导，保留在 `checks/pilot/`。根据真实稳定性和资源记录填写 `pilot_acceptance.json`；example 中的 false/UNREVIEWED 不能当作通过。
6. `-Action Run` 才启动正式计算。脚本校验预检/先导/基流依赖；长算不设自动完成时限，也不假定步数上限代表已收敛。
7. 稳态保存重启后执行 `-Action CheckpointProbe`，从所有 MPI rank 原生文件重新读取，计算真实 RHS/Ḣ/加速度；用额外迭代变化建立误差预算。随后可用 `python tools/case_tools.py accept-baseflow --case . --evidence 实际验收.json` 冻结给下游读取的重启。
8. 原生重启名为 `SF_Results00000.flowsfg` 与 `.shksfg`（编号依 rank 变化），不能混用旧版本、不同分区或缺少记录的重启。LNS 从零扰动历史重新起算。

## 尚待满足的条件

{holds_text}

`baseflow_acceptance.example.json` 中 1e-10 只是待实际预算核实的初始建议，不能自动证明对最小扰动足够精确。`production_probe.exe` 不推进时间；它通过也不证明长期稳定或收敛。

## 输出与后处理

保留 stdout/stderr、run_record.json、原生 RESU/LNSResults、完整 VTS/PVTS、初始网格和带实际时间戳的采样。`tools/extract_case_observables.py` 可读取原生 appended-raw Float32 VTS，导出墙面/激波边界 XYZ 与可用场；它要求明确提供实际时间，不从帧号猜时间，不执行 FFT。Float32 场不能替代双精度原生残差验收。定量积分前核实极轴 ghost、周期重复点及物理范围。

`reference/` 是核对用原始参考数据/来源记录。网格误差、幅值标度、两站位及三维响应须根据实际新结果计算；不能由当前配置或短测预填结论。

性能任务先执行 `tools/rebuild.ps1 -Optimized` 得到独立优化构建，再核对物理解与真实残差并记录哈希；当前检查构建的耗时不能用作性能结论。每物理区间/同精度总成本比较复用对应 NS/LNS 运行记录。源码中的 Linux Makefile 和 MPI 接口尚需目标环境干净构建验证。

Linux 另附 `bash tools/build_case_linux.sh`：只在独立副本中给两次MPI_Bcast加入显式泛型接口并规范main.o依赖行，再尝试干净构建；不会加全局 `-fallow-argument-mismatch`，也不会覆盖检查版Windows程序。此兼容性方案在本机没有Linux编译器/MPI验收，不能把“脚本已准备”计作Linux问题已完成。Linux目标新二进制、原生测试及其哈希须另行验收后才能接入正式计算。
''',encoding='utf-8')
        (case/'requirements.txt').write_text('''# Running/preparing/extracting: Python >=3.10 standard library only.
# Replotting later with the supplied style helper:
numpy>=1.26
matplotlib>=3.8
''',encoding='ascii')
        # References stay separate from solver initialization; no old checkpoints are copied.
        refdir=R/'inputs/pointwise_sources'/('cylinder' if 'cylinder' in ident else 'cone' if 'cone' in ident else 'parabola' if 'parabola' in ident else 'hifire_profiles')
        if refdir.exists():
            for p in refdir.iterdir():
                if p.is_file() and p.suffix.lower() in ['.dat','.json','.csv'] and p.stat().st_size<2_000_000:shutil.copy2(p,case/'reference'/p.name)
        for name in ['curve_analysis.json','pressure_normalization_check.json']:
            shutil.copy2(R/'results/pointwise_short'/name,case/'reference'/name)
        write(case/'files.sha256.json',{p.relative_to(case).as_posix():sha(p) for p in sorted(case.rglob('*')) if p.is_file()})
        cases.append(meta)
    # L01/L02 reuse the medium cylinder; no duplicate production solution is scheduled.
    for family in ['cylinder','cone']:
        code='C03_cylinder' if family=='cylinder' else 'C04_cone'
        task=['L02'] if family=='cylinder' else ['L03']
        for level in ['L1','L2','L3']:
            ident=f'{task[0]}_{family}_{level}_GMRES'
            add(ident,f'{"圆柱" if family=="cylinder" else "倾斜钝锥"} {level} 稳态网格验证',R/'inputs/production_designs_v4'/code/level/'Config.cfg',
                dict(StepsWriteData=200,StepsOutputScreen=20),task+(['L01'] if family=='cylinder' and level=='L2' else []),['R1.2','R1.9b'] if family=='cylinder' else ['R1.2','R1.2b','R1.9a'])
    add('L01_cylinder_L2_RK4','圆柱中网格显式稳态对照',R/'inputs/production_designs_v4/C03_cylinder/L2/Config.cfg',
        dict(Select_Kind_Solver=1,StepsWriteData=200,StepsOutputScreen=20),['L01'],['R1.8'],notes='与 L02_cylinder_L2_GMRES 使用相同初态、物理条件和离散。')
    add('L01_cylinder_L2_DPLUR_optional','圆柱中网格 DPLUR 可选对照',R/'inputs/production_designs_v4/C03_cylinder/L2/Config.cfg',
        dict(Select_Kind_Solver=2,StepsWriteData=200,StepsOutputScreen=20),['L01'],['R1.8'],optional=True)
    para=R/'inputs/paired_parabola_compact/NS/Config.cfg'
    base='L04_parabola_baseflow'
    common=dict(Nx=181,Nx_head=181,Ny=161,Nz=8,npx0=2,npz0=2)
    add(base,'抛物前缘修复版共同基流',para,dict(**common,AnalysisType=1,IF_Continue_Calculate=0,IF_FixedDeltaTime=0,
        Select_Kind_Solver=3,TotalTimeSteps=50000000,LNS_STEPS_MAX=50000000,StepsWriteData=200,StepsOutputScreen=20),['L04'],['R1.1a','R1.1c','R1.1e','R1.M09'],
        notes='181×161×8 为本次明确的新控制设计，不冒称找回原论文两分支生产 Config；旧 compact 81×51×8 重启未复制。')
    period=2*math.pi/(15*(1+1/15));dt=period/n
    for method in ['NS','LNS']:
        for lev,mul in [('dt',1),('dt2',2),('dt4',4)]:
            changes=dict(common);changes.update(AnalysisType=2 if method=='NS' else 3,IF_Continue_Calculate=1,
              IF_Continue_LNS=0,IF_FixedDeltaTime=1,FixedDeltaTime=f'{dt/mul:.17e}',LNS_dt=f'{dt/mul:.17e}',
              TotalTimeSteps=periods*n*mul,LNS_STEPS_MAX=periods*n*mul,StepsWriteData=(n//128)*mul,StepsOutputScreen=1000*mul,epsilon='5e-4',Select_Kind_Solver=1)
            add(f'L05_parabola_{method}_{lev}',f'抛物前缘 {method} 时间步 {lev}',para,changes,['L05','L06'],['R1.1a','R1.1c','R1.1e'],parent=base,
                optional=lev=='dt4',notes=f'新有限窗口设计为{periods}个输入强迫周期；不预设已周期化，未达到所需状态时从同一基流另建更长窗口。候选 dt={dt/mul:.17g}，来自实际本网格初始CFL界的保守细化，仍须基流后复核。每周期128帧，3级输出物理时刻一致；dt/4 在前两级未能分辨时使用。')
    for label,eps in [('eps2p5e4','2.5e-4'),('eps1p25e4','1.25e-4')]:
        ch=dict(common);ch.update(AnalysisType=2,IF_Continue_Calculate=1,IF_Continue_LNS=0,IF_FixedDeltaTime=1,
          FixedDeltaTime=f'{dt/4:.17e}',LNS_dt=f'{dt/4:.17e}',TotalTimeSteps=periods*4*n,LNS_STEPS_MAX=periods*4*n,
          StepsWriteData=(n//128)*4,StepsOutputScreen=4000,epsilon=eps,Select_Kind_Solver=1)
        add(f'L06_parabola_NS_{label}',f'抛物前缘 NS 幅值 {eps}',para,ch,['L06'],['R1.1a','R1.1e'],parent=base,
            notes='与 L05 NS_dt4 的5e-4形成三幅值；共用 LNS_dt4，可在同一线性初/边值条件下缩放，不重复计算LNS。若dt/2已足够，可统一改为经验证的共同精细步长后重建整组输入。')
    hf=R/'inputs/hifire_same_setup/dd59_migration_draft/E-4/Config.cfg'
    hb='L07_hifire_baseflow'
    hfhold=['目标大网格的几何、壁法向线/度量及资源尚未验收；先在目标机器完成预检并对照恢复的构型资料。']
    add(hb,'HIFiRE 真三维共同基流',hf,dict(AnalysisType=1,IF_Continue_Calculate=0,IF_FixedDeltaTime=0,
       Select_Kind_Solver=3,StepsWriteData=200,StepsOutputScreen=50),['L07'],['R1.1g','R1.4c'],holds=hfhold,
       notes='ModelType=4 是指定提交的HIFiRE几何；保留192-rank分区，当前本机不启动。')
    for method in ['NS','LNS']:
        for lev,mul in [('dt',1),('dt2',2),('dt4',4)]:
            add(f'L07_hifire_{method}_{lev}',f'HIFiRE {method} E-4 时间步 {lev}',hf,
                dict(AnalysisType=2 if method=='NS' else 3,IF_Continue_Calculate=1,IF_Continue_LNS=0,IF_FixedDeltaTime=1,
                Select_Kind_Solver=1,FixedDeltaTime=f'{1e-7/mul:.17e}',LNS_dt=f'{1e-7/mul:.17e}',
                TotalTimeSteps=200000*mul,LNS_STEPS_MAX=200000*mul,StepsWriteData=2000*mul,StepsOutputScreen=50*mul),
                ['L07','L09'],['R1.1g','R1.4c','R1.8'],parent=hb,optional=lev=='dt4',holds=hfhold,
                notes='新控制窗口 t=0..0.02，不冒称原时间原点；k=3700及基准dt=1e-7和0.0002输出间隔保留。时间细化只改变新积分步长，不修改旧频率/帧/FFT。')
    for label,eps in [('E3','0.005'),('E2','0.05')]:
        add(f'L07_hifire_NS_{label}_optional',f'HIFiRE {label} 可选幅值对照',hf,
            dict(AnalysisType=2,IF_Continue_Calculate=1,IF_Continue_LNS=0,epsilon=eps,TotalTimeSteps=200000,LNS_STEPS_MAX=200000),
            ['L07'],['R1.1g'],parent=hb,optional=True,holds=hfhold,notes='依作者确认，只由E-4改epsilon；其余同E-4新窗口，不由目录名猜参数。')
    add('L08_cone_L2_legacy_target','钝锥中网格旧出口目标压力控制',R/'inputs/production_designs_v4/C04_cone/L2/Config.cfg',
        dict(StepsWriteData=200,StepsOutputScreen=20),['L08'],['R1.6'],
        notes='与 L03_cone_L2_GMRES 比较；唯一生产源码改动 pinf=1（旧目标），切线由Tapenade重新生成。其余GCL/LF/边界与时间方法保持一致；不是退回整个dd59旧求解器。')
    perfhold=['性能前需独立优化构建，并证明物理解/真实残差与检查构建相符；当前bin为检查构建，不可据其耗时宣称算法效率。']
    for method,solver in [('GMRES',3),('RK4',1)]:
        add(f'L09_cylinder_{method}_timing','圆柱同精度 '+method+' 重复计时',R/'inputs/production_designs_v4/C03_cylinder/L2/Config.cfg',
            dict(Select_Kind_Solver=solver,StepsWriteData=200,StepsOutputScreen=20),['L09'],['R1.8'],holds=perfhold,
            notes='在目标机器以相同收敛误差预算至少独立重复3次，复制目录为run01/run02/run03，不能把同一结果重复计入。NS/LNS成本复用L05/L07同物理窗口的记录。')
    for ranks,px,pz in [(1,1,1),(2,2,1),(4,2,2),(8,4,2)]:
        add(f'L10_cylinder_np{ranks:02d}',f'圆柱中网格 {ranks} rank 强扩展',R/'inputs/production_designs_v4/C03_cylinder/L2/Config.cfg',
            dict(npx0=px,npz0=pz,StepsWriteData=200,StepsOutputScreen=20),['L10'],['R1.8'],holds=perfhold,
            notes='物理网格固定；每个rank配置至少重复3次。先比较并行重组后真实解和RHS，再比较墙钟、采样工作集和效率。')
    # Include real short-check evidence rather than checking production boxes in advance.
    evidence={
        'operator_taylor':R/'results/operator_taylor/acceptance_implicit_01/analysis.json',
        'time_tests':R/'results/temporal_native/acceptance_time_01/analysis.json',
        'production_zero_step':R/'results/production_preflight/coarse_03/analysis.json',
        'pack_probe_checks':R/'results/long_case_pack_short_checks/analysis.json'}
    for case in cases:
        p=out/case['case_id']
        for name,f in evidence.items():shutil.copy2(f,p/'provenance'/f'{name}.json')
        if case['legacy_pressure_target_control']:
            shutil.copy2(control_evidence,p/'provenance/outlet_control_taylor.json')
        if 'parabola' in case['case_id']:
            shutil.copy2(boundfile,p/'provenance/new_grid_initial_probe_metrics.csv')
            shutil.copy2(R/'results/new_parabola_grid_zero_step/run_record.json',p/'provenance/new_grid_initial_probe_run.json')
        # Last manifest includes all static files, including added evidence.
        write(p/'files.sha256.json',{f.relative_to(p).as_posix():sha(f) for f in sorted(p.rglob('*')) if f.is_file() and f.name!='files.sha256.json'})
    rec=dict(baseline=BASE,prepared_at=datetime.datetime.now().astimezone().isoformat(),case_count=len(cases),
       production_runs_launched=False,all_required_static_inputs_staged=True,
       generated_baseflow_outputs_included=False,old_checkpoints_copied=False,
       frequency_sampling_postprocessing_changed=False,parabola_new_run_step_plan=dict(steps_per_period=n,period=period,periods=periods,frames_per_period=128,
       initial_dt_bound=initial_dt_bound,dt=period/n,basis='<= one quarter of actual fresh 181x161x8 initial CFL bound; reconfirm after baseflow convergence; long-time stability not yet validated'),
       source_archives=dict(default=sha(zdefault),legacy_control=sha(zcontrol)),cases=cases)
    write(out/'cases_manifest.json',rec)
    with (out/'补算case索引.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['case','内容','任务','审稿意见','Nx','Ny','Nz','MPI','前置基流','可选','状态'])
        for c in cases:w.writerow([c['case_id'],c['title'],','.join(c['task_ids']),','.join(c['review_ids']),*c['grid'],c['ranks'],c['baseflow_case'] or '',c['optional'],'未运行；先验收前置条件'])
    lines=['# 长时间补算：一 case 一文件夹','',f'共 {len(cases)} 个独立配置目录。所有目录均为静态准备，未启动长算。','',
      '每个目录含：Config.cfg、原配置、独立source.zip、检查版SFSolver.exe与零步probe、准备/运行/重启验收脚本、参考数据、绘图风格、验收说明和SHA256。软件前提为兼容Windows Intel MPI/Fortran/MKL运行环境及Python3；不是Linux可执行包。','',
      '## 执行顺序','',
      '1. L02圆柱和L03钝锥三网格基流；L01复用圆柱中网格GMRES，另有RK4和可选DPLUR。',
      '2. L04抛物前缘共同基流验收后，按依赖准备L05两方法三步长、L06三幅值。dt/4为条件性精化；幅值标度默认复用它，允许整组重建为已验证步长。',
      '3. L07先完成目标大网格几何/资源检查，再共同基流、E-4 NS/LNS和时间细化；E-2/E-3为可选。',
      '4. L08用相同钝锥L2设置，只恢复旧出口目标，与L03中网格控制比较；不把所有修复的总差异称作出口效应。',
      '5. L09/L10须用另建且数值核对过的优化构建，至少3次计时；NS/LNS同物理时长成本复用L05/L07，避免重复求解。','',
      '## 状态与限制','',
      '- “文件已准备”不等于“计算已完成”。父case未生成并验收前，子case的重启文件不会存在，Prepare会明确阻止启动。',
      '- 不提供虚构基流、空壳重启、示例通过证书或伪造结果；example.json均明确未验收。',
      '- 每份Config是新的可追溯控制设计，候选步长/长时稳定性尚未验证；按原生CFL和短先导统一冻结整组参数。不能只改NS或LNS一侧。',
      '- HIFiRE保留160×151×160/192 rank目标，当前本机未做该规模初始化或资源验收。',
      '- 当前检查构建使用/Od和bounds检查；不作为性能数据。Linux构建验收仍单列待办。',
      '- 旧频率、旧帧与FFT全部冻结；新时间步细化保留相同输出物理时刻。',
      '- L08代码只有旧目标压力这一项实验性恢复，其Taylor短测证明导数一致性，不证明旧出口物理上合理。',
      '- `tools/extract_case_observables.py`导出墙面/外边界；完整空间收敛、误差阶、幅相/反射分析须等真实结果后实施并验收。','',
      '## 目录索引','', '| case | 对应任务 | 基流依赖 | 可选 |','|---|---|---|---|']
    for c in cases:lines.append(f'| [{c["case_id"]}]({c["case_id"]}/README_中文.md) | {", ".join(c["task_ids"])} | {c["baseflow_case"] or "独立起算"} | {"是" if c["optional"] else "否"} |')
    (out/'README_补算顺序.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(dict(case_count=len(cases),path=str(out),production_runs_launched=False),ensure_ascii=False))
if __name__=='__main__':main()
