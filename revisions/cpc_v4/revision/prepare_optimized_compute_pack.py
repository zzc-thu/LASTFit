"""Prepare isolated current cases and serial review queue; never launches a job."""
from pathlib import Path
import json,hashlib,shutil,re,zipfile,sys,csv
R=Path(__file__).resolve().parents[1];OLD=R/'Long_Calculation_Cases/Required_20261126';OUT=R/'Long_Calculation_Cases/Optimized_20261126';P=R/'code/LASTFit_portability_repair'
sys.path.insert(0,str(OLD/'A01_cylinder_G1/tools'))
from case_tools import edit,config
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def cp(src,dst):dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
def main():
 assert not OUT.exists(),'Preserve existing preparation';OUT.mkdir()
 source=OLD/'A01_cylinder_G1/source.zip'
 with zipfile.ZipFile(source) as z:entries={n:z.read(n) for n in z.namelist()}
 entries['tests/native_grid_template.f90']=(P/'tests/native_grid_template.f90').read_bytes()
 entries['tools/build_optimized.ps1']=(P/'tools/build_optimized.ps1').read_bytes()
 shared=OUT/'shared';shared.mkdir()
 with zipfile.ZipFile(shared/'source.zip','w',zipfile.ZIP_DEFLATED) as z:
  for n,b in entries.items():z.writestr(n,b)
 cyl_source=R/'code/LASTFit_dd59ee8e59a3_baseline/example/circular_cylinder/Config.cfg'
 cy=config(cyl_source);hi=R/'inputs/hifire_same_setup/dd59_migration_draft/E-4/Config.cfg'
 rows=[]
 specs=[]
 for i,g in enumerate([(51,31,20),(101,61,20),(201,121,20)],1):specs.append((f'A0{i}_cylinder_G{i}',g,None,'cylinder_grid',False))
 for i,g in enumerate([(80,76,80),(112,106,112),(160,151,160)],1):specs.append((f'H0{i}_hifire_G{i}_baseflow',g,None,'hifire_grid',i>1))
 for i,e in enumerate([5e-4,2.5e-4,1.25e-4],4):specs.append((f'H0{i}_hifire_NS_eps{e:.2e}',(80,76,80),e,'hifire_NS',False))
 specs.append(('H07_hifire_LNS',(80,76,80),5e-4,'hifire_LNS',False))
 for name,method in [('P01_cylinder_RK4_cold',1),('P02_cylinder_GMRES_cold',3)]:specs.append((name,(101,61,20),method,'cold_timing',False))
 for ranks in [1,2,4,8]:specs.append((f'P_scale_np{ranks:02d}',(101,61,20),ranks,'scaling',False))
 for name,grid,arg,kind,optional in specs:
  root=OUT/name;root.mkdir();is_h=kind.startswith('hifire');src=hi if is_h else OLD/'A01_cylinder_G1/Config.cfg';text=src.read_text(encoding='utf8')
  vals=dict(Nx=grid[0],Ny=grid[1],Nz=grid[2],Nx_head=(grid[0]//2 if is_h else grid[0]),npx0=2,npz0=4,AnalysisType=1,IF_Continue_Calculate=0,IF_Continue_LNS=0,TotalTimeSteps=5000001,StepsOutputScreen=50,StepsWriteData=5000,IF_FixedDeltaTime=0,CFL_Start=.3,CFL_End=.6,Select_Kind_Solver=3)
  if not is_h:
   for k in ['mach_ref','gamma','re_ref','te_ref','pr_ref','twall','r_head','lmodel','theta_p_deg','aoa_deg']:vals[k]=cy[k]
  if kind=='cold_timing':vals.update(Select_Kind_Solver=arg,npx0=2,npz0=2)
  if kind=='scaling':vals.update(npx0=arg,npz0=1,TotalTimeSteps=300,StepsWriteData=300)
  if is_h:vals.update(ModelType=4,k_infty=3700,Pert_Type=1,epsilon=5e-4)
  parent=None
  if kind in ['hifire_NS','hifire_LNS']:
   parent='H01_hifire_G1_baseflow';period=2*3.141592653589793/(3700*(1+1/6));steps=2**18;dt=period/steps
   vals.update(AnalysisType=(3 if kind=='hifire_LNS' else 2),epsilon=arg,IF_Continue_Calculate=1,IF_FixedDeltaTime=1,FixedDeltaTime=dt,LNS_dt=dt,TotalTimeSteps=8*steps,LNS_STEPS_MAX=8*steps,StepsWriteData=steps//128)
  for k,v in vals.items():text=edit(text,k,v)
  (root/'Config.cfg').write_text(text,encoding='ascii')
  for rel in ['run_case.ps1','launch_case.cmd','baseflow_acceptance.example.json','pilot_acceptance.example.json'] :cp(OLD/'A01_cylinder_G1'/rel,root/rel)
  for p in (OLD/'A01_cylinder_G1/tools').iterdir():
   if p.is_file():cp(p,root/'tools'/p.name)
  for rel in ['SFSolver.exe','production_probe.exe']:cp(OLD/'A01_cylinder_G1/bin'/rel,root/'bin'/rel)
  cp(shared/'source.zip',root/'source.zip');cp(src,root/'provenance/Config.source.cfg')
  cp(R/'revision/interpolate_native_initial.py',root/'tools/interpolate_native_initial.py')
  cp(P/'tests/native_grid_template.f90',root/'tools/native_grid_template.f90')
  meta=dict(case_id=name,title=name,baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',grid=list(grid),ranks=int(vals['npx0']*vals['npz0']),baseflow_case=parent,optional=optional,status='not_run',production_result_exists=False,requires_pilot=True,hard_holds=['真实网格/基流/时间步/资源待检查；准备文件不代表验收。'],review_ids=(['R1.1e','R1.1g'] if parent else ['R1.8'] if kind in ['cold_timing','scaling'] else ['R1.2']),kind=kind,cold_start=(kind in ['cold_timing','scaling']),warm_start_required=(kind in ['cylinder_grid','hifire_grid']),interpolated_initial_accepted=False,checked_build_not_performance=True,source_zip_sha256=sha(root/'source.zip'))
  if parent:meta['hard_holds']+=['须同一验收基流；候选时间步和8周期只是设计，不宣称周期化或稳定。']
  if kind in ['cold_timing','scaling']:meta['hard_holds']+=['只可用通过同状态/RHS核验的独立优化构建计时，不能用bin中的Od检查版作效率结论。']
  dump(root/'case.json',meta)
  dump(root/'analysis_spec.json',dict(kind=kind,convergence='真实Q-RHS及H/V/激波加速度；额外迭代误差低于网格差和最小扰动',initial_state_rule='第8点计时使用统一冷初场；其他网格优先使用来源明确的收敛场插值并重新收敛',performance='记录目标机器、优化编译选项、所有MPI进程总内存及墙钟；NS/LNS按同物理周期比较',grid_refinement='HIFiRE体网格比例1.4、10/7，不伪报恒定2倍比；采用实际网格尺度比较，三网格只用于定常量',frequency='历史输入、帧和FFT不动；新计算k=3700，按输入相位和真实时间戳高密度输出'))
  (root/'README_中文.md').write_text('本case尚未启动。\n'+('需先插值生成初场、再续算验收；不能把插值结果当已收敛。\n' if meta['warm_start_required'] else '依赖与运行门槛见case.json；不可跳过。\n')+'本目录bin为检查版；性能任务须换独立优化版并记录哈希。新网格生成和插值流程见上级README及tools。\n',encoding='utf8')
  for d in ['RESU','RESU_STEADY','GridTemplate','INIT','CheckFiles','checks','analysis']:(root/d).mkdir()
  dump(root/'files.sha256.json',{p.relative_to(root).as_posix():sha(p) for p in root.rglob('*') if p.is_file()})
  rows.append(meta)
 # Historical seeds are not labelled accepted. Native files remain read-only at source.
 seeds=[('HIFiRE_90x81x80',Path('I:/Result/Hifire5b/RESU_new'),Path('I:/Result/Hifire5b/Config.cfg')),('HIFiRE_160x151x160',Path('I:/Result/Un_Hifire_fine/RESU'),R/'code/LASTFit_dd59ee8e59a3_baseline/example/hifire5_acoustic/Config_E4_fine.cfg'),('cylinder_101x61x20',R/'code/LASTFit_dd59ee8e59a3_baseline/example/circular_cylinder/restart',cyl_source)]
 for name,folder,conf in seeds:
  dest=shared/'initial_candidates'/name;dest.mkdir(parents=True)
  for p in folder.glob('SF_Results*.*sfg'):cp(p,dest/p.name)
  cp(conf,dest/'Config.source.cfg');dump(dest/'PROVENANCE_NOT_ACCEPTED.json',dict(source=str(folder),source_config=str(conf),current_operator_accepted=False,files={p.name:sha(p) for p in dest.iterdir() if p.is_file()}))
 dump(OUT/'cases_manifest.json',dict(cases=rows,production_launched=False,user_latest_authorized_sequential_runs=True,performance_cold_only=True,source_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'))
 (OUT/'README_先读.md').write_text('''# 优化后的补算入口

最新安排：第8点用圆柱统一冷初场比较RK4/GMRES墙钟、总MPI内存及强扩展。其余定常基流优先用已收敛同模型场插值到新网格作为初场，续算验收；没有把插值场当成收敛结果。
圆柱三网格优先，HIFiRE三网格80×76×80、112×106×112、160×151×160也已准备，后两套按资源作为备选，勿与圆柱重复默认全跑。HIFiRE三幅值NS和一份LNS优先共用H01验收基流；若选择H03作生产响应，必须同时改四个响应case的网格/分区/父基流并重冻结，不能混配。
旧11目录为历史材料。当前目录中16个case不等于16个必跑长算：4个P_scale为固定工作量短测，H02/H03为备选空间研究。

## 初场与新网格

shared/initial_candidates保存两个HIFiRE原生候选和圆柱旧场；每组配原配置和SHA，未冒称修复后已收敛基流。
每个case含Config、当前源ZIP、检查版可执行文件、预检/构建/运行/验收脚本。native_grid_template.f90只调用当前基准的几何生成，不计算RHS、不推进时间；需独立编译后在目标case的只读配置副本(IF_Continue_Calculate=0)生成GridTemplate。Q是常量占位，不能运行生产或作为基流。
之后用tools/interpolate_native_initial.py，把真实源场插到该目标模板，输出至新的独立目录。必须提供源/目标配置、来源接受证据(或明确allow-unaccepted-seed)、geometry-reviewed和物理wall-tolerance。脚本检查维度、物理条件、周期/极轴映射、壁面配准、密度/压力及原文件SHA；分别插Q和H/V，再沿目标壁法向重建坐标。该插值是正性检查后的初值转移，不宣称积分守恒或高阶精度。
插值输出须在独立case副本采用，切换IF_Continue_Calculate=1并记录新Config/SHA；原配置不得悄悄改动。运行前检查壁面/激波边界投影、Jacobian、真实RHS和步长；不能仅因旧ShockV小就出具accepted_baseflow。
只有真实基流验收后，case_tools prepare才把精确同版本/同网格/同分区场交给NS/LNS。完整过程不覆盖原始科研数据。

## 第8点性能

bin为Od检查构建，不是性能版。source.zip带build_optimized.ps1，使用O2/fp:precise独立构建；先与检查版同状态/RHS核对，再用其计时。P01/P02同网格同统一冷初场、同物理条件及收敛预算，记录初值摘要；短pilot通过后才开始完整求解。每次重复另建run子目录，不能覆盖上次。
MPI扩展用相同总网格和固定工作量；NS/LNS比较按实际可用稳定步长的同一物理周期，不能只报每步耗时。Linux原生验收单独记录，Windows优化构建不能替代。
''',encoding='utf8')
 print(json.dumps(dict(folder=str(OUT),cases=len(rows),hifire_grids=[[80,76,80],[112,106,112],[160,151,160]],solver_launched=False),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
