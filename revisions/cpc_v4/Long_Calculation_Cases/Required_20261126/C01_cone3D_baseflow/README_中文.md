# C01_cone3D_baseflow：攻角1°钝锥三维共同基流

状态：**未启动；静态准备，非已完成结果。** 唯一代码基准 `dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`。

- 网格：120 × 151 × 40；MPI：8 ranks。
- 共同基流依赖：`无；本目录求稳态基流`。
- 审稿对应：R1.1g。
- 120×151×40，8 ranks，AoA=1°；选择已存在完全匹配网格的重启作续算初值，避免另造全尺寸HIFiRE基流。该例为新增验证，不替换原论文钝锥生产数据。

## 文件与执行

本目录独立包含Config、原配置、修复源包、Windows检查版求解器/物理域零步检查器、运行/重启验收脚本和分析约定。若有warm_start，它只作未收敛初值，已原样复制到RESU，不产生accepted_baseflow.json。子响应目录不预装旧基流。

`launch_case.cmd -Action Verify` 只校验文件；`Prepare` 只在父目录有真实基流验收后传递文件。`Preflight`/`Pilot`/`Run` 会运行原生程序，本轮均不调用。所有case的Run仍被hard_holds及基流/先导验收门槛阻止。

有兼容Intel运行环境时可直接使用bin；在别的平台用source.zip独立构建，Windows见tools/rebuild.ps1，Linux见tools/build_linux.sh（Linux目标未原生验收）。独立构建不会自动替换冻结bin。优化构建须另记哈希并先核对物理解与RHS，才能用于性能结论。

详细输出、站位、窗口和验收见analysis_spec.json。填充example JSON不等于真实验收。运行前成对更新输入、门槛和files.sha256.json；不要只改NS或LNS一侧。
