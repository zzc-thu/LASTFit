"""Record the author's latest coarse/fine concurrent continuation instruction."""
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
def main():
 p=R/'revision/current_execution_plan.json';d=json.loads(p.read_text(encoding='utf8'))
 d.update(date='2026-11-27',first_priority='coarse/fine concurrent cylinder continuation; retain medium',active_code='code/LASTFit_projected_implicit_repair',active_master='revision/run_cylinder_parallel_study.py',queue=[['A01_cylinder_G1','A03_cylinder_G3'],'R1.8 cylinder cold timing and fixed-work scaling','HIFiRE common baseflow and three NS amplitudes plus one LNS'],medium_new_iterations=0,medium_status='Retain author-designated published native field; provenance verified for temperature/heat flux, no newly recertified fixed point under repaired operator.',initial_state='Both grids originate from interpolation of retained medium; preserve completed continuation and exactly repartition to four ranks.',concurrency=dict(coarse_MPI_ranks=4,fine_MPI_ranks=4,threads_per_rank=1,disjoint_physical_cores=True),GMRES=dict(dimension=40,restarts=4,relative_tolerance=.1),production_converged=False)
 p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
 note='''# 当前圆柱粗细网格并行续算（2026-11-27）

作者已指定：只续算粗网格51×31×20和细网格201×121×20；当前101×61×20中网格保留，不重新推进。两套初场均来自原中网格插值；已经算出的有效步数保留，不重置冷场。实际目录是A01/A03下面的parallel_np04，各自提供4进程原生文件、Config、源码包和求解器。

总控为revision/run_cylinder_parallel_study.py，派生两个独立case工作程序。各4个MPI进程，每进程1线程；分别绑定逻辑核0/2/4/6和8/10/12/14（8个互不重复的物理核心）。当前进度见results/cylinder_grid_convergence_20261126/progress.json。不可额外启动重复总控。control.json在批次边界暂停，不破坏检查点。

当前代码为code/LASTFit_projected_implicit_repair。GMRES核心未改；修复隐式系统的边界代数行RHS/action选择，避免原始边界PDE残差主导总线性判据而掩盖独立方程未解好。默认预算仍10维、2次重启；本次Config显式40维、4次重启，容差仍0.1。原始非线性/AD原函数及物理边界条件、历史频率/帧/FFT未改。最终13配置、234项阈值检查、12项MPI比较通过；证据见GMRES_current_audit_checks.json。64 MB/rank MPI缓冲区通过1/4进程实际输出汇聚验证。

新粗细结果须满足：独立方程归一化RHS≤1e-9、边界投影变化≤1e-11、激波速度/加速度≤1e-10，额外迭代壁压/热流/H漂移≤1e-8。原始代数行PDE残差另列；不放宽阈值以制造收敛。中网格已核实为文章温度/热流原生数据源，保留作者指定的已有解；本次没有重新证明它在修复算子上的固定点，不能据此报告严格同算子的三网格阶次或GCI。历史壁压曲线另存，不混充同一状态。

粗细验收后，以共同物理壁面角度比较三套场的壁压、热流、激波位置；热流使用共同归一化。自动写回论文和中文回复的内容按词句标红；生成PDF仍须视觉核对。未验收结果不能计作审稿意见完成。当前稿件和回复入口保持revision/current_delivery.json。第8点圆柱统一冷初场性能试验、后续HIFiRE响应不与本轮并行启动。

Git以dd59为唯一起点，分支revision/cpc-v4-nose-20261126；只同步固定输入、验证源码和已经结束的作业，排除正在改写的检查点及私人运行环境。旧父版、历史输入与结果均保留。
'''
 (R/'revision/圆柱三网格执行说明.md').write_text(note,encoding='utf8')
 p=R/'revision/长时间计算任务清单.md';old=p.read_text(encoding='utf8');start=old.index('1. **先完成圆柱三网格**');end=old.index('\n2. **第8点',start)
 old=old[:start]+'''1. **先完成圆柱粗细网格并行续算**：51×31×20与201×121×20，各4个MPI进程、单线程且使用不同物理核心；初场来自当前中网格插值，保留已完成检查点。101×61×20中网格按作者指定保留，不重新推进。当前修正版为code/LASTFit_projected_implicit_repair，入口为revision/run_cylinder_parallel_study.py。粗细共同门槛是独立物理方程归一化RHS≤1e-9、边界投影≤1e-11、激波速度/加速度≤1e-10、额外迭代壁压/热流/H漂移≤1e-8。原始代数行PDE残差另列。验收后与已有中网格在相同物理坐标比较；不宣称中网格已在修复算子上重新验收，不报告严格同算子三网格阶次/GCI。实测结果再写入论文和逐条回复并逐词标红。'''+old[end:]
 p.write_text(old.replace('# 当前长算顺序与验收（2026-11-26）','# 当前长算顺序与验收（2026-11-27）'),encoding='utf8')
if __name__=='__main__':main()
