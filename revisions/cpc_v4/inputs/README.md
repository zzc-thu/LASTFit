# 统一输入与量纲入口

代码唯一基准：`dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`。本轮未修改求解器、未启动计算。

| 材料 | 内容与状态 |
|---|---|
| [HIFiRE三幅值设置](hifire_same_setup/README.md) | 按作者确认只改epsilon，保留历史记录及dd59迁移草案；不是已验证生产输入 |
| [抛物面两分支统一输入](paired_parabola_compact/README.md) | 共用完整基流的81×51×8诊断草案；不冒充181×161×8论文生产配置 |
| [量纲约定](normalization_contract.json) | 参考长度、Re、压力、声波以及傅里叶系数/峰值振幅定义 |
| [14份配置清单](configuration_inventory.csv) | 来源、网格、分区、分支实际步长、频率与尺度换算 |
| [本机与Git检索记录](local_and_git_config_search.json) | 164份本机CFG、13条Git历史CFG路径及匹配候选 |
| [输入核对结果](unified_input_checks.json) | 9份配置键、共用基流字节/记录及尺度关系通过；没有求解器验证结果 |
| [完整源码核查报告](../revision/出口极轴及生产输入量纲核查.md) | 已确认出口、极轴、非定常指标和时间约定差异，以及下一步修复顺序 |

各草案中的`ready_for_production=false`仍有效。原文件副本及哈希在`evidence/`；源代码基准在`../code/LASTFit_dd59ee8e59a3_baseline/`，保持不修改。之后的修复需另建副本并保存相对该提交的补丁。
