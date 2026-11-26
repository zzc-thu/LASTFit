# 近壁遮挡段方向修正预览

上一轮 `temperature_nearwall_complete` 的绿色遮挡段向同一处近乎竖直收拢，属于无足够方向约束的外推伪影，已撤回该预览的视觉验收状态。其拓扑或源图清晰区像素误差通过，并不意味着未观测区的外推正确。

本轮仅重建 Zhong 图中 6.75、6.50、6.25、6.00 四级的遮字近壁段，其他 28 个参考分支逐点保留。清晰笔画仍来自该幅原图，保留原有纵向范围，未通过截短解决。遮挡区的入口方向采用同温度上半幅参考线较宽区间的方向作为约束（上下限为该方向斜率的 ±15%），约束缺测区不向竖直方向收拢。未复制上半幅的坐标，也未将计算曲线坐标作为拟合目标；本文结果用于事后判断整体趋势。

这四段中被字符、粗黑带遮蔽的位置不能视为独立读图数据。共同坐标 CSV 的 `support_kind` 单独标记 `obscured_source_direction_reconstruction`；这些段只用于示意连续趋势，不得据此计算三个方法独立验证的误差或宣称几乎重合。能独立比对的证据仍是各自原图的可辨笔画。

当前四个区间模型见 `crossvalidation.json` 的 `directional_nearwall_repairs`；旧 `nearwall_completion_repairs` 相应条目已标记被替代。模型为 y 方向三次样条，由 `source_knots`、`x_controls`、`source_y_start` 表示。脚本 `revision/repair_temperature_nearwall_direction.py`，独立核查 `audit_temperature_nearwall_direction.py`。当前预览文件名含 `direction_corrected`。

原图对照为 `figures_new/short_completion/temperature_nearwall_direction_source_check.png`。计算场、正文 LaTeX 和论文 PDF 均未修改，未启动 CFD 计算。本轮仍是绘图预览。
