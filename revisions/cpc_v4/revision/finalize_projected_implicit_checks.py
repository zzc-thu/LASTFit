"""Freeze evidence and activate the independently validated implicit-row repair."""
from pathlib import Path
import sys,json,hashlib,difflib,shutil,datetime
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from run_cylinder_grid_convergence import metrics,read,verify_probe,residual,dump,sha,D,O
from windows_cpu_topology import physical_core_cpu_lists
P=R/'code/LASTFit_portability_repair';C=R/'code/LASTFit_projected_implicit_repair'
def main():
 suite=R/'results/implicit_native/acceptance_independent_rows_final_20261127/analysis.json';analysis=read(suite)
 assert analysis['status']=='PASS' and len(analysis['cases'])==13 and not analysis['failures']
 assert read(R/'revision/mpi_buffer_capacity_checks.json')['status']=='PASS'
 root=O/'A01_cylinder_G1';old=metrics(root/'jobs/algebraic_linear_audit_old_01/linear_acceptance_audit.csv');masked=metrics(root/'jobs/algebraic_linear_audit_corrected_01/linear_acceptance_audit.csv');budget=metrics(root/'parallel_np04/jobs/gmres_selected_m40_audit_01/linear_acceptance_audit.csv')
 assert old['packed_true_relative_residual']<.1 and old['independent_true_relative_residual']>1
 assert masked['linear_status']!=0 and masked['packed_true_relative_residual']==masked['independent_true_relative_residual']
 assert budget['linear_status']==0 and budget['independent_true_relative_residual']<=.1 and budget['algebraic_rhs_L2']==0
 a=metrics(root/'jobs/convergence_b00046_cfl1300_probe/probe_metrics.csv');b=metrics(root/'jobs/final_probe_equivalence_02/probe_metrics.csv')
 assert a.keys()==b.keys();errors={k:abs(a[k]-b[k])/max(1.,abs(a[k])) for k in a};assert max(errors.values())<1e-12
 coarse=metrics(root/'parallel_np04/jobs/selected_system_pilot_probe_01/probe_metrics.csv');verify_probe(coarse)
 fine_root=O/'A03_cylinder_G3/parallel_np04';fine=metrics(fine_root/'jobs/corrected_fullbuild_pilot_probe_01/probe_metrics.csv');verify_probe(fine)
 assert read(fine_root/'jobs/corrected_fullbuild_pilot_01/run_record.json')['exit_code']==0
 parent={p.relative_to(P).as_posix():sha(p) for p in (P/'src').iterdir() if p.is_file() and not p.name.endswith('~')}
 child={p.relative_to(C).as_posix():sha(p) for p in (C/'src').iterdir() if p.is_file() and not p.name.endswith('~')}
 changed=[p for p in parent if parent[p]!=child[p]]
 assert set(changed)=={'src/Module_Krylov.f90','src/Read_Para.f90','src/Makefile','src/Module_Parallel.f90','src/OutputResults.f90'},changed
 original=(P/'src/Module_Krylov.f90').read_text(encoding='utf8');current=(C/'src/Module_Krylov.f90').read_text(encoding='utf8')
 core=lambda s:s[s.index(' subroutine gmres('):s.index(' end subroutine gmres')]
 assert core(original)==core(current),'Generic GMRES algorithm changed unexpectedly'
 patch=''.join(''.join(difflib.unified_diff((P/p).read_text(encoding='utf8').splitlines(True),(C/p).read_text(encoding='utf8').splitlines(True),fromfile='parent/'+p,tofile='child/'+p)) for p in changed)
 (C/'projected_implicit_full.patch').write_text(patch,encoding='utf8')
 manifest=read(C/'IMPLICIT_ROW_MANIFEST.json');manifest.update(child_source_sha256=child,changed_production_files=changed,validation_status='PASS',generic_GMRES_algorithm_unchanged=True,implicit_suite=suite.relative_to(R).as_posix(),MPI_buffer_bytes=64000000,GMRES_default_dimension=10,GMRES_default_restarts=2,production_inputs_dimension=40,production_inputs_restarts=4,relative_linear_tolerance=.1,production_activated=True)
 dump(C/'IMPLICIT_ROW_MANIFEST.json',manifest)
 build=C/'build_optimized_R18';gate=dict(status='PASS',baseline=manifest['baseline'],solver_exe=(build/'SFSolver.exe').relative_to(R).as_posix(),probe_exe=(build/'steady_acceptance_probe.exe').relative_to(R).as_posix(),solver_sha256=sha(build/'SFSolver.exe'),probe_sha256=sha(build/'steady_acceptance_probe.exe'),source_manifest=(C/'IMPLICIT_ROW_MANIFEST.json').relative_to(R).as_posix(),validation=suite.relative_to(R).as_posix(),scope='Validated software/operator selection plus bounded native pilots; no steady convergence claim.',raw_nonlinear_and_AD_changed=False)
 dump(R/'revision/active_solver_build.json',gate)
 report=dict(status='PASS',old_false_acceptance=old,corrected_default_budget_rejects_honestly=masked,corrected_explicit_budget=budget,generic_GMRES_algorithm_unchanged=True,nonlinear_probe_max_scaled_difference=max(errors.values()),implicit_configurations=13,diagnostic_records=analysis['diagnostic_records'],numeric_threshold_checks=analysis['numeric_threshold_checks'],MPI_comparisons=len(analysis['MPI_comparisons']),coarse_before=residual(metrics(root/'jobs/convergence_b00049_cfl1300_probe/probe_metrics.csv')),coarse_after_five_steps=residual(coarse),fine_first_step_independent_residual=residual(fine),steady_solutions_accepted=False,active_build=gate)
 dump(R/'revision/GMRES_current_audit_checks.json',report)
 # Resume from preserved advanced checkpoints, not from a fresh cold state.
 history=R/'revision/history/pre_parallel_projected_continuation_20261127';history.mkdir(exist_ok=True)
 for name,seed in [('A01_cylinder_G1',root/'parallel_np04/jobs/selected_system_pilot_01/RESU'),('A03_cylinder_G3',fine_root/'jobs/corrected_fullbuild_pilot_01/RESU')]:
  p=D/(name+'_progress.json')
  if p.exists():
   assert not (history/p.name).exists();shutil.copy2(p,history/p.name);state=read(p)
  else:state=dict(case=name,grid=[201,121,20],history=[],accepted=False,next_batch=1)
  state.update(status='ready_to_resume_parallel',checkpoint=str(seed),next_cfl=(1300. if name.startswith('A01') else 128.),exe_sha256=gate['solver_sha256'],probe_sha256=gate['probe_sha256'],build_transition='Correct selected implicit rows, verified same raw nonlinear/AD operator; four-rank exact repartition; explicit 40-by-4 Krylov budget',accepted=False)
  dump(p,state)
  meta=read(O/name/'active_run_case.json');meta['production_activated']=True;dump(O/name/'active_run_case.json',meta)
  dump(D/('control_'+name+'.json'),dict(batch_steps=(10 if name.startswith('A01') else 2),max_cfl=8192.))
 control=read(D/'control.json');control.update(pause_after_batch=False);dump(D/'control.json',control)
 doc=f'''# 当前GMRES排查与修正（2026-11-27）

发现的错误在生产隐式系统的代数边界行组装与线性误差评价。通用GMRES子程序本体未修改；本轮非对称已知解、重启、零右端、预算耗尽、奇异算子、真实AD作用、MPI分区及Taylor检查未检出核心迭代算法错误。

同一旧检查点：原版报告总线性相对残差{old['packed_true_relative_residual']:.6g}，但独立方程为{old['independent_true_relative_residual']:.6g}。壁面等代数边界的原始PDE右端不趋于零，却主导原归一化与Krylov逼近。更新后又由物理边界投影覆盖这些自由度，因此总线性判据通过不保证真正独立方程解得充分。

修正同时作用于RHS和矩阵向量乘积：壁面、规定的model1首端、一级格式复制出口的代数行不作为演化方程；其未使用的修正槽保留独立I/dt行。激波H/V保持。原始非线性残差、原始AD程序、物理边界条件和历史频率/采样/FFT均未改。仅在外层隐式离散系统选择独立行。

修正后，原10维、2次重启预算在同点给出{masked['independent_true_relative_residual']:.6g}并诚实返回未收敛。新增显式输入GMRES_Dimension、GMRES_Restarts，默认仍10、2；当前续算输入40、4，容差始终0.1。4进程实际检查点线性残差{budget['independent_true_relative_residual']:.6g}，总量与独立量一致，无代数行伪残差污染。

最终全量优化构建：13配置，{analysis['diagnostic_records']}条诊断、{analysis['numeric_threshold_checks']}项阈值检查、{len(analysis['MPI_comparisons'])}项MPI对比通过。新隐式残差的独立有限差分Taylor测试二阶下降。与旧冻结检查点的原始PDE诊断最大归一化差异为{max(errors.values()):.3g}。这属于算子/有限步验证，尚不等于三个网格已稳态收敛。

实际粗网格5步先导：独立归一化RHS由{report['coarse_before']:.6g}降至{residual(coarse):.6g}；激波仍未达最终阈值。细网格已完成1步及正性/网格检查，尚未收敛。

并发设置：粗、细各4个MPI进程，每进程1线程，分配互不重叠物理核心；只续算这两套。中网格原始Git场已核实为本文温度/热流数据源，保持只读，不重新时间推进。壁压旧曲线独立存档，不假称同一快照。

MPI缓冲区从每进程800 MB减至64 MB；活动缓冲发送仅在带屏障的二维输出汇聚中使用，新增容量检查。1/4进程不均匀分区实际汇聚逐值一致。8进程的保留提交量减少约5.888 GB，此项不改变PDE或线性算子。

当前代码：code/LASTFit_projected_implicit_repair；唯一代码基准仍dd59ee8e59a3。父版及旧检查点未覆盖。实际进度：results/cylinder_grid_convergence_20261126/progress.json。粗细均通过最终验收后才写入论文与逐条回复的实际对比，并逐词标红；生成PDF后仍需视觉核对。
'''
 (R/'revision/GMRES排查与修正_20261127.md').write_text(doc,encoding='utf8')
 print(json.dumps({k:v for k,v in report.items() if k not in ['active_build','old_false_acceptance','corrected_default_budget_rejects_honestly','corrected_explicit_budget']},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
