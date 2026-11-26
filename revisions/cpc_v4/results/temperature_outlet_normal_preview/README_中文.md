# 三组曲线、近壁出口近似正交预览

用户明确要求：近壁回转线在竖直出口处近似水平，只显示 Present、Kopriva、Zhong 三组比较线，近似一致地平顺延续。本轮撤去浅色重建图例，并统一这三组的显示。

参考线的近壁出口臂采用用户指定的边界重建条件：公共物理坐标中的出口切向水平；出口臂的终端区间按原图较宽区间的走向保持单调，不让像素锯齿造成反翘。完整局部回转曲线仍由一段三次样条拟合，不拼接水平直线。原图可辨笔画用于定位，独立源图边框约束出口位置。近壁回转后的上侧出口臂施加该条件，下侧/来向臂按原图保留。

这项正交条件是用户指定的重建假设，不是从扫描图直接测得的精确出口导数。数据中 `user_requested_outlet_normal_condition` 和 CSV 的 `user_condition_outlet_normal_reconstruction` 明确记录范围。此前近壁遮挡段的配对源图重建继续保留在元数据中，不能把这些缺测重建当作独立数值验证。清晰区像素拟合误差也不是 CFD 误差或实验不确定度。

红色计算场和等值线顶点没有修改，只以圆角线连接显示。三个比较组都绘到各自数据端点，短端帽只补足虚线在边框处的视觉空档，未改变坐标。

脚本：`revision/preview_temperature_outlet_normal.py`、`plot_temperature_outlet_normal.py`、`audit_temperature_outlet_normal.py`。原图对照为 `figures_new/short_completion/temperature_outlet_normal_source_check.png`；最新比较图名称含 `outlet_normal`。当前入口 `revision/temperature_figure_current_preview.json`。主文 PDF/LaTeX 未替换，未启动计算。
