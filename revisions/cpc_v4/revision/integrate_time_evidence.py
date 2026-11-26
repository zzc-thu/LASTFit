from pathlib import Path
import json,re,hashlib
R=Path(__file__).resolve().parents[1]
T=json.loads((R/'results/temporal_native/acceptance_time_01/analysis.json').read_text(encoding='utf-8'))
S=json.loads((R/'results/operator_taylor/acceptance_time_spot_01/analysis.json').read_text(encoding='utf-8'))
assert T['status']==S['status']=='PASS'
orders=T['cases'][0]['values']['oscillator_order']
p=R/'revision/finalize_implicit_code.py';s=p.read_text(encoding='utf-8')
s=s.replace("['src/Initial_Grid.f90','tests/native_case_preflight.f90']","['src/Initial_Grid.f90','src/Module_LNS.f90','tests/native_case_preflight.f90']")
s=s.replace("active=['Unified_Primal.f90'",'''temporal=json.loads((R/'results/temporal_native/acceptance_time_01/analysis.json').read_text(encoding='utf-8'))
spot=json.loads((R/'results/operator_taylor/acceptance_time_spot_01/analysis.json').read_text(encoding='utf-8'))
assert temporal['status']==spot['status']=='PASS'
for name in ['LNS_Solver_RHS','LNS_BC_update']:
    now=re.search(r'(?im)^  subroutine '+name+r'\\b.*?^  end subroutine '+name,(repo/'src/Module_LNS.f90').read_text(encoding='utf-8'),re.S|re.M).group()
    assert now==(R/'revision/history/pre_time_fix_source'/(name+'.txt')).read_text(encoding='utf-8'),name
active=['Unified_Primal.f90' ''')
s=s.replace("report='revision/隐式路线修复与生产准备报告.md')","temporal_native=temporal,Taylor_after_time_fix=dict(status=spot['status'],cases=spot['native_cases'],direction_region_checks=spot['direction_region_checks']),LNS_RHS_and_BC_adapter_bodies_unchanged=True,report='revision/隐式路线修复与生产准备报告.md')")
s=s.replace('变化文件为Initial_Grid.f90和独立零步驱动','变化文件为Initial_Grid.f90、独立零步驱动和Module_LNS.f90的时间推进／强迫采样；LNS残差与边界适配器函数体逐字不变')
s=s.replace('仍未验收：真实生产基流收敛','另完成：RK4起步、AB4强迫历史与H′推进一致、全部扰动分支赋值、XYZ同步和续算契约；4组时间短测及2组当前构建Taylor抽检通过。时间短测的解析振子阶不等于实际CFD时间收敛。\n\n仍未验收：真实生产基流收敛')
s=s.replace("'results/production_preflight/coarse_03']:","'results/production_preflight/coarse_03','results/temporal_native/acceptance_time_01','results/operator_taylor/acceptance_time_spot_01']:")
s=s.replace("'长时间计算任务清单.md','隐式路线修复与生产准备报告.md'","'长时间计算任务清单.md','隐式路线修复与生产准备报告.md','LNS时间推进修复与短验证.md'")
s=s.replace('频率、采样、后处理和23张原图未改。新设计','频率、采样、后处理和23张原图未改。新LNS强迫的历史时间取值已按AB4修正，不等于改动输入频率；旧LNS历史没有新积分契约时须重新起算。新设计')
p.write_text(s,encoding='utf-8')
desc=f'''# LNS时间推进修复与短验证

代码仍在`code/LASTFit_implicit_repair`；旧源码、构建脚本和修复源包保存在`revision/history/pre_time_fix_source`。本轮没有运行生产非定常算例。

修复内容：

- 原前三步Euler／AB2／AB3起步改为3步经典RK4，半步强迫按相应时刻计算。
- 后续AB4对共享线性算子的加权状态和上游强迫使用同一组历史权重；新时刻的边界投影重新使用该时刻的强迫。
- H′由AB4加权V′推进，修复原来始终Euler更新H′的问题。
- slow、entropy及原else扰动分支统一计算相位、状态和材料时间导数，消除未赋值的临时相位；else分支保留基准指定的密度＋横向速度振幅，未改写成另一个物理模态。
- Cartesian primitive场使用共享极轴／MPI映射；同步X/Y/Z三坐标。
- 续算需兼容的新积分标记，核对网格、分区、扰动类型、时间步、波数、振幅、相速、γ、Mach及下一步号。旧格式不静默混用；基流文件仍需另行按SHA校验，这个标记不是完整基流来源证明。

输入波数、相速公式、频率、采样间隔、旧FFT及23张原图未改；修复的是时间方法对既定波形的取值。

短验证`results/temporal_native/acceptance_time_01`：4组（常规／极轴，各1／4核）通过。

- 每组检查4个扰动分支×3种时间取值（整数／半步／AB4历史），实际生产采样器对解析公式的绝对差小于5×10⁻¹⁵。
- 使用生产RK4向量例程、AB4权重和实际强迫采样器，解析受迫振子在4级步长下的3个观测阶为{', '.join(f'{o:.5f}' for o in orders)}。这验证时间算法组合，不是实际流场的物理时间独立性证据。
- 实际曲线网格耦合切线入口：零扰动／零强迫起步误差为0；小强迫起步有限且非零；Y/Z坐标同步正确。6个1／4核汇总量对比的最大相对差为{max(c['relative'] for c in T['MPI_comparisons']):.6e}；这里只比较全局绝对值和，不冒称全场逐点相等。
- 新积分契约接受、改变时间步拒绝、缺失旧标记拒绝共3个控制通过。未以此宣称完整中断续算结果已逐点复现。

共享原函数、GCL、边界和生成AD代数无改动；`LNS_Solver_RHS`和`LNS_BC_update`函数体与修复前逐字一致。此前13配置／780项Taylor保留；当前构建另抽检2配置／{S['direction_region_checks']}项通过，目录`results/operator_taylor/acceptance_time_spot_01`。没有将本轮抽检说成完整13配置重算。

仍需长算：修复后的共同基流、NS／LNS时间步独立性、幅值标度和真三维响应。旧物理曲线未由这次修复重新生成。
'''
(R/'revision/LNS时间推进修复与短验证.md').write_text(desc,encoding='utf-8')
p=R/'revision/update_implicit_manuscript.py';s=p.read_text(encoding='utf-8')
anchor="frozen=[p for p in before.split"
insert='''change('The perturbation system is advanced explicitly in physical time using a fourth-order Adams-Bashforth scheme with lower-order startup steps,',
       'The perturbation system is advanced explicitly in physical time using a fourth-order Adams--Bashforth scheme with three classical fourth-order Runge--Kutta startup steps,','Fourth-order startup of the coupled perturbation state')
change("where $\\\\bm{\\\\phi}(\\\\bm{Q}')=[\\\\bm{R}',V',a_s']^T$ is the linearized right-hand side.",
       "where $\\\\bm{\\\\phi}(\\\\bm{Q}',\\\\tau)=[\\\\bm{R}',V',a_s']^T$ includes the prescribed time-dependent upstream disturbance. All three state components use the same history weights, including the shock-height equation. At a fixed base flow, the linear operator is evaluated on the weighted state and the prescribed forcing is combined at the corresponding historical times. The algebraic boundary projection then uses the forcing at the new time. The startup stages evaluate it at their Runge--Kutta stage times.",'Consistent AB forcing history and shock-height update')
temporal=json.loads((R/'results/temporal_native/acceptance_time_01/analysis.json').read_text(encoding='utf-8'))
spot=json.loads((R/'results/operator_taylor/acceptance_time_spot_01/analysis.json').read_text(encoding='utf-8'))
orders=temporal['cases'][0]['values']['oscillator_order']
para=("\\\\paragraph{Temporal integration checks.} The repaired forcing sampler is checked against its analytic waveform for four prescribed disturbance branches at integer, half-stage, and AB-weighted history times. Four regular/polar one/four-rank configurations pass these checks and zero/small-forcing coupled-startup smoke checks. The production RK4 startup routine, AB4 weights, and harmonic sampler are also exercised on an analytically solved forced oscillator using four halved time steps; the observed orders are "+', '.join(f'{v:.3f}' for v in orders)+". This is a time-algorithm check, not physical-flow temporal convergence. After the temporal changes, two current-build Taylor configurations pass "+str(spot['direction_region_checks'])+" direction/region checks; the shared spatial primal, generated tangent, and LNS RHS/BC adapter bodies are unchanged from the complete thirteen-configuration suite. Three-dimensional perturbation coordinates are synchronized in all Cartesian components. A compatible integration marker is required to resume the repaired LNS state histories; legacy histories must be restarted. The physical temporal-refinement calculations remain separate.\\n\\n")
change(r'\\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}',para+r'\\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}','Short temporal evidence and restart boundary')
'''
assert anchor in s
s=s.replace(anchor,insert+'\n'+anchor,1)
p.write_text(s,encoding='utf-8')
p=R/'revision/长时间计算任务清单.md';s=p.read_text(encoding='utf-8')
s=s.replace('先完成的短工作和实际结果见','RK4起步、AB4强迫历史／激波位移和三维坐标同步已修复，4组时间短测与2组当前构建Taylor抽检通过，详见[LNS时间推进报告](LNS时间推进修复与短验证.md)。旧LNS历史不与新方法静默混用，后续LNS重新起算。\n\n先完成的短工作和实际结果见',1)
p.write_text(s,encoding='utf-8')
p=R/'revision/隐式路线修复与生产准备报告.md';s=p.read_text(encoding='utf-8')
s=s.replace('后续只对初始化单元和零步驱动重编译、重新链接。','后续对初始化／LNS时间推进单元及独立驱动重编译、重新链接。')
s=s.replace('b101f9f2020bd6a77de47da35dab8c9c4b7088a3e6fbf9a0710103b7544e1fd4',hashlib.sha256((R/'code/LASTFit_implicit_repair/build_clean/SFSolver.exe').read_bytes()).hexdigest())
s=s.replace('初始化修复在完整Taylor结束后进行，变化文件仅为`Initial_Grid.f90`及零步驱动；','初始化及时间推进修复在完整Taylor结束后进行，变化文件为`Initial_Grid.f90`、`Module_LNS.f90`及零步驱动；LNS残差／边界适配器函数体不变；')
s='> **时间推进补充**：已修复RK4起步、AB4强迫历史与H′同步推进、三维坐标和续算契约。详见[LNS时间推进修复与短验证](LNS时间推进修复与短验证.md)。以下完整Taylor发生在时间修复之前；当前构建另做2配置／120项抽检，空间核心及残差／边界适配器不变。\n\n'+s
p.write_text(s,encoding='utf-8')
p=R/'inputs/production_readiness_after_short_checks.json';s=json.loads(p.read_text(encoding='utf-8'))
s.update(temporal_native='PASS: 4 configurations',current_build_Taylor_spot='PASS: 2 configurations; 120 checks',new_LNS_histories_required=True)
p.write_text(json.dumps(s,ensure_ascii=False,indent=2),encoding='utf-8')
print('Temporal evidence integrated into code/package and manuscript builders')
