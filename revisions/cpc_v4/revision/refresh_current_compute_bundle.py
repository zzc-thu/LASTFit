"""Refresh reproducible input files, excluding live job outputs from immutable hashes."""
from pathlib import Path
import json,hashlib,zipfile,shutil
R=Path(__file__).resolve().parents[1];O=R/'Long_Calculation_Cases/Optimized_20261126';P=R/'code/LASTFit_portability_repair'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 paths=[p for top in ['src','tests','tools','docs'] for p in (P/top).rglob('*') if p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts and p.suffix.lower() not in ['.obj','.mod','.o','.exe','.pdb']]
 paths += [P/'README.md',P/'LICENSE',P/'portability_parent.json']
 archive=O/'shared/source.zip'
 with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
  for p in paths:
   if p.exists():z.write(p,p.relative_to(P).as_posix())
  z.writestr('SOURCE_SCOPE.json',json.dumps(dict(baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',source='accepted implicit/time/GCL parent plus Makefile/Read_Para portability and final steady checkpoint I/O changes; geometry/interpolation/probe tools added without changing solver mathematics',files={p.relative_to(P).as_posix():sha(p) for p in paths if p.exists()}),indent=2))
 cases=[]
 for root in O.iterdir():
  if not (root/'case.json').exists():continue
  shutil.copy2(archive,root/'source.zip')
  for name in ['interpolate_native_initial.py','run_native_job.py']:shutil.copy2(R/'revision'/name,root/'tools'/name)
  for name in ['native_grid_template.f90','native_hifire_grid_light.f90','production_probe_owned.f90','steady_acceptance_probe.f90']:shutil.copy2(P/'tests'/name,root/'tools'/name)
  shutil.copy2(P/'build_clean/native_hifire_grid_light.exe',root/'bin/native_hifire_grid_light.exe')
  shutil.copy2(P/'build_clean/SFSolver.exe',root/'bin/SFSolver.exe')
  shutil.copy2(P/'build_optimized_R18/SFSolver.exe',root/'bin/SFSolver_optimized.exe')
  shutil.copy2(P/'build_optimized_R18/steady_acceptance_probe.exe',root/'bin/steady_acceptance_probe.exe')
  m=json.loads((root/'case.json').read_text(encoding='utf8'));m.update(source_zip_sha256=sha(archive),geometry_only_driver_built=True,zero_step_or_pilot_does_not_imply_convergence=True)
  if root.name.startswith('A0'):
   m['execution_priority']='current first priority: interpolated warm-start cylinder convergence; compare only after genuine convergence'
   records=[json.loads(p.read_text(encoding='utf8')) for p in (root/'jobs').glob('*/run_record.json')]
   m['production_started']=any(v.get('action')=='solver' for v in records)
   statepath=R/'results/cylinder_grid_convergence_20261126'/(root.name+'_progress.json')
   state=json.loads(statepath.read_text(encoding='utf8')) if statepath.exists() else {}
   m['status']=state.get('status','initial_interpolated_not_started')
   m['production_result_exists']=state.get('accepted',False)
  m['binary_sha256']={p.name:sha(p) for p in (root/'bin').glob('*.exe')}
  m['steady_acceptance_scope']='independent physical differential equations plus raw checkpoint boundary projection, shock velocity/acceleration, extra-iteration quantity drift; raw algebraic PDE rows reported separately'
  dump(root/'case.json',m)
  files={p.relative_to(root).as_posix():sha(p) for p in root.rglob('*') if p.is_file() and 'jobs' not in p.relative_to(root).parts and p.name!='files.sha256.json'}
  dump(root/'files.sha256.json',files);cases.append(m)
 p=O/'cases_manifest.json';old=json.loads(p.read_text(encoding='utf8'));old.update(cases=cases,production_launched=True,first_priority='cylinder grid convergence A01 then A02 then A03; cold performance postponed',source_zip_sha256=sha(archive));dump(p,old)
 note='''
## 最新执行顺序（覆盖前面的概括）

作者已授权逐项长算，并指定先完成圆柱粗/中/细网格：51×31×20、101×61×20、201×121×20。初值来自旧中网格的已保存收敛场，插值/重分区后用当前修复算子继续至共同残差和额外迭代漂移门槛，再比较壁压、热流和激波位置。中网格也须通过当前算子的真实RHS验收，不能只靠旧文件名判定已收敛。
第8点圆柱统一冷初场的完整计时在网格研究后进行；其余基流优先插值续算。HIFiRE三网格全部保留备选，不默认与圆柱空间研究同时长算。旧频率/帧/FFT保持不变。
results/cylinder_grid_convergence_20261126及各A目录/jobs是实际进度证据；空输出、零步检查、短pilot及插值成功都不代表稳态已接受。source.zip及files.sha256.json只用于冻结输入，运行中jobs文件另有独立记录，不能拿变化中的文件做输入哈希。
'''
 p=O/'README_先读.md';s=p.read_text(encoding='utf8')
 if '## 最新执行顺序' in s:s=s.split('## 最新执行顺序')[0]
 p.write_text(s+note,encoding='utf8')
 dump(R/'revision/current_execution_plan.json',dict(date='2026-11-26',first_priority='cylinder grid convergence',folder=O.relative_to(R).as_posix(),cylinder_grids=[[51,31,20],[101,61,20],[201,121,20]],initial_state='interpolated/repartitioned archived converged medium field; continue under current operator',queue=['A01_cylinder_G1','A02_cylinder_G2','A03_cylinder_G3','R1.8 cylinder cold timing and fixed-work scaling','HIFiRE common baseflow and three NS amplitudes plus one LNS'],optional_HIFiRE_grids=[[80,76,80],[112,106,112],[160,151,160]],production_authorized=True,production_started=True,production_converged=False,progress='results/cylinder_grid_convergence_20261126/progress.json',external_research_job_paused_with_permission=True,frequency_frames_fft_modified=False))
 (R/'revision/长时间计算任务清单.md').write_text('''# 当前长算顺序与验收（2026-11-26）

当前入口为`Long_Calculation_Cases/Optimized_20261126`，状态见`revision/current_execution_plan.json`及`results/cylinder_grid_convergence_20261126/progress.json`。覆盖旧33、11及7项设计的默认执行顺序。

1. **先完成圆柱三网格**：51×31×20、101×61×20（当前原网格）、201×121×20；由已有中网格收敛场插值/重分区作为初场，统一修复版/物理参数继续收敛。共同门槛是5个守恒量在独立物理自由度上的真实归一化RHS≤1e-9、原检查点到共享边界投影的归一化变化≤1e-11、激波速度/加速度≤1e-10，以及额外迭代壁压/热流/H漂移≤1e-8。壁面、拟合激波等代数边界的原始PDE残差单独报告，不混入独立方程稳态判据。若舍入底限或迭代问题阻碍该门槛，必须先报告并定位，不人为改写为通过。三套全部验收后在相同物理角度比较壁压、壁面热流、激波位置与范数，迭代误差须明显小于网格差异。
2. **第8点圆柱性能**：统一冷初场的RK4与GMRES到相同精度的完整计时；记录优化构建、硬件、墙钟和全MPI作业内存。小规模强扩展做固定工作量，不默认每个rank重复完整冷收敛。LNS成本按同物理周期比较。当前Od检查版不能作性能结论；O2/fp:precise版已构建并完成同状态/RHS短核对，仍需各实际作业验收。
3. **HIFiRE主算例**：优先同一套可承受网格的共同基流验收/续算，三个小幅UnSF与一个LNS，统一基流/尺度/输入相位/时间控制，回答幅值标度、真正三维及极轴响应。LNS不限定于声波，但本次验证选快声波。
4. **HIFiRE三网格备选**：80×76×80、112×106×112、160×151×160，全部保留输入及网格生成工具；资源足够再求解稳态。网格比例为1.4和10/7，不声称固定2倍比，不默认再跑全部网格的全部扰动幅值。已收敛场插值只作加速初值，不能替代新网格收敛。

只有第8点完整计时要求统一从冷初场开始；其他已有基流优先复用/插值续算。新的扰动响应本身仍需真实时间积分。

条件追加：实际出口旧/新目标影响不可忽略时的旧目标对照；NS/LNS时间误差影响结论时的dt/2；旧HIFiRE E-2/E-3/E-4时序不足以作可信谐波评价时的必要续算。历史频率、旧帧和FFT本轮仍冻结。

非长算仍须跟进：原抛物前缘两个站位/3.90%差异来源或替换说明；圆头原配置/历史来源；圆柱外部定量参照；图6原扰动场；Linux原生构建。这些不能因整理清单而计作完成。
''',encoding='utf8')
 print('Current compute bundle and latest priority list refreshed; active job outputs preserved.')
if __name__=='__main__':main()
