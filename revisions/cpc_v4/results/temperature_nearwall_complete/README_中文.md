# 近壁笔画补全与截图折弯修正

本轮对应下半幅 Zhong 5.75 级等值线的短折弯，以及上下半幅仍提前结束的近壁段。上一轮主要重拟合了上半幅，所以下半幅的这个旧接头确实仍然存在。

采用 y 为独立坐标的连续三次样条描述局部斜向笔画。原有端点的 y 范围全部保留；可以继续从原图追踪的笔画向前延长，不能用缩短线段消除回钩。截图中字符边缘造成的近乎竖直小钩改为顺接清晰斜向线段的连续曲线。拟合在远离末端的一侧保留原坐标，连接其局部切向与曲率估计。

观测与重建区分记录：`isolated_native_centre` 是可辨笔画的中心；`visible_outer_edge_estimate` 是粗带可见边缘给出的中心估计；`adjoining_source_trend_interpolation` 是文字遮挡区中按相邻清晰笔画趋势补出的段，不是从像素直接读出的测量点。后两者权重较低。对于遮挡区还约束同一幅参考图内相邻温度线的顺序，防止外推交叉。未把像素阶梯作为真实曲率，也未把参考位置逐线移到计算线。

用户允许参考本文结果理解整体趋势。本轮独立检查使用本文对应温度的等值线作较宽区间的方向核对，不参与参考坐标拟合；方向夹角仅为绘图排错依据，不能据此宣称完成生产网格验证。计算场及原论文文件的 SHA 保持不变。

当前区间模型与观测见 `crossvalidation.json` 的 `nearwall_completion_repairs`，修订段以其中的 `source_knots`、`x_controls`、`source_y_start` 为准；继承的早期模型字段仅为历史。共同坐标 CSV 额外给出 `support_kind`，区分遮挡重建和源图描线。完整数据与脚本可重复生成，独立检查见 `checks.json`。

预览：`temperature_nearwall_target_completed_source.png` 是截图对应区域的原图/上一版/本轮三列放大；`temperature_nearwall_wall_completed_source.png` 是上下半幅近壁总览。比较图前缀为 `cylinder_temperature_threeway_nearwall_complete`，以及 `cylinder_temperature_wall_nearwall_complete`。均位于 `figures_new/short_completion`。

脚本：`revision/complete_temperature_nearwall.py`、`plot_temperature_nearwall_complete.py`、`audit_temperature_nearwall_complete.py`。仅生成预览，尚未替换论文 PDF/LaTeX。未启动 CFD 计算。
