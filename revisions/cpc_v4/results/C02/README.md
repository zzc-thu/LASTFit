# C02 原生验证

25组主测试与2组Cartesian对照已完成。**当前曲线网格实现未严格保持自由来流。** 详细报告：`../../revision/C02_三维动网格GCL与自由来流验证.md`。

原始数据与分析：`runs/characterization_01/`。正式求解器源码、频率处理、旧图与论文均未改。

编译使用生产修复版的冻结对象副本；调用实际度量、差分、MPI函数及逐行提取的生产通量分裂段。边界采用均匀状态相容条件，无粘子系统推进，未施加RH／无滑移条件。

在Intel oneAPI环境下：`powershell -File code/build_gcl.ps1`；`powershell -File code/run_gcl.ps1 -SuiteName 新名称`。直角控制由`prepare_affine_control.py`生成，使用单独可执行文件，不能替代曲线主测试。
