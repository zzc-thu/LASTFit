"""Keep the running computation entry distinct from published paper snapshots."""
from pathlib import Path
import json,shutil,datetime
R=Path(__file__).resolve().parents[1]
note='''# 当前圆柱三网格验证入口

本轮已获作者授权启动。当前优先顺序为圆柱粗→中→细：51×31×20、101×61×20、201×121×20。三个初场均已由已有中网格收敛结果插值或重分区生成，原始结果未覆盖。中网格同样需要通过当前修复算子的稳态验收。

实际状态：`results/cylinder_grid_convergence_20261126/progress.json`；每个case的`jobs`保留实际配置、可执行文件哈希、初场来源、原生输出、采样内存和返回码。脚本为`revision/run_cylinder_grid_convergence.py`，可用`--resume`从记录的检查点继续；`control.json`可以在批次间暂停，不终止正在保存的原生作业。切勿同时启动第二份控制程序。

判据：独立物理方程归一化真实RHS≤1e-9，原始检查点的边界投影变化≤1e-11，激波速度和加速度≤1e-10，再额外迭代核对壁压、热流和H漂移≤1e-8。壁面/拟合激波等代数边界的原始PDE残差独立报告，不误作内部稳态方程残差。反向测试已确认能检出特意扰动的壁面检查点。原生程序的增量残差停止标记不足以替代这些验收。

优化构建在相同状态的诊断/RHS核对通过；新增“稳态结束时保存检查点”仅为I/O修正，10步新旧二进制Q、XYZ、H、V完全相同，且验证了步数少于周期导出间隔时最终状态仍被保存。数学算子、非线性/AD原函数及历史频率、帧、FFT均未因本轮续算调整。

粗网格存在较大伪时间步下GMRES线性残差不满足容差的情况。失败作业完整保留，控制程序回退到先前检查点、减小伪时间步；不接受失败修正、不调宽线性容差冒充收敛。伪时间步仅加速定常求解，不用于扰动物理时间步。

只有三套都验收后，`revision/compare_cylinder_three_grids.py`才允许输出对比图、共同壁面角度CSV与中细网格差异；会另查额外迭代误差相对网格差异的比例。图风格延续Python、Times New Roman和统一线型，壁压、热流、激波位置各一面板；不使用每条曲线各自峰值归一化掩盖幅值差异。只在壁面/法向二倍加密，均匀展向20点不变。

论文和中文回复仍为`revision/current_delivery.json`标识的已有结果快照。尚未把未收敛网格结果写进论文，也没有增加“审稿意见已完成”计数；获得实际结果后再逐词标红补入。第8点统一冷初场性能及HIFiRE扰动计算排在本项后，当前不并行启动。

Git同步分支：`revision/cpc-v4-nose-20261126`，以dd59为唯一起点。运行中的可变检查点不得复制成“冻结完成结果”；只同步不可变输入、代码、已有论文以及已结束作业的快照。
'''
(R/'revision/圆柱三网格执行说明.md').write_text(note,encoding='utf8')
for name in ['LNS_HIFiRE可行性与当前待补计算_20261126.md']:
 p=R/'revision'/name;s=p.read_text(encoding='utf8')
 marker='> 最新执行决定：'
 if marker not in s:
  s=s.split('\n',1)[0]+'\n\n'+marker+'作者已指定先做圆柱粗/中/细网格，已授权长算并实际开始。下文“未启动”和7项HIFiRE合并设计为此前讨论快照，执行顺序以`current_execution_plan.json`及`圆柱三网格执行说明.md`为准。\n\n'+s.split('\n',1)[1]
  p.write_text(s,encoding='utf8')
p=R/'AGENTS.md';s=p.read_text(encoding='utf8');marker='## 当前运行优先级：圆柱三网格'
if marker in s:s=s.split(marker)[0]
s+='\n\n'+marker+'\n\n2026-11-26作者已授权长算、优先本任务内存，并指定先用圆柱51×31×20、101×61×20、201×121×20做网格无关性验证。三个初场已从保存的中网格收敛场插值/重分区生成，使用当前优化修复版继续至真实验收；不是从冷场重算。实际包为`Long_Calculation_Cases/Optimized_20261126`（含后续备选共16目录），进度在`results/cylinder_grid_convergence_20261126`，详情见`revision/圆柱三网格执行说明.md`。上述“所有长算未启动”和“7个HIFiRE核心case”为历史状态，已被本项覆盖；不得并行启动多个续算控制程序。当前方程算子未改，仅新增稳态最终保存；原始代数边界PDE残差与独立自由度稳态范数分开，边界约束和激波量分别验收。图/论文只在三网格真正收敛后补写结果并逐词标红；当前18/11/2审稿状态不因准备/先导运行增加。\n'
p.write_text(s,encoding='utf8')
p=R/'revision/current_delivery.json';d=json.loads(p.read_text(encoding='utf8'));d.update(paper_result_snapshot_unchanged=True,current_compute_plan='revision/current_execution_plan.json',current_compute_notes='revision/圆柱三网格执行说明.md',current_long_case_pack='Long_Calculation_Cases/Optimized_20261126',current_prepared_case_directories=16,current_production_runs_launched=True,new_three_grid_results_in_paper=False)
p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
print('Current runtime notes updated; published manuscript bytes unchanged.')
