# 近壁和激波侧端点原图核查

本轮对应两个局部截图。底图始终是原始扫描图；上半幅为 Kopriva，下半幅为 Zhong，分别使用原有几何配准。

1. Kopriva 的 6.00、5.75、5.50 三条参考线末端不同程度地进入了与壁面合并的黑带。6.00 末端形成明显小回钩，5.50 还沿混并带跟踪了一段。现在从原曲线中删除这些不可独立辨认的末段，终点取后续笔画持续可分离的位置。不在黑带中猜画缺失曲线，也不把参考端点接到计算壁面。
2. 激波侧按各自原图的激波笔画中心与等值线局部切向补足短交点段，补段均核查了原始黑色笔画支持。拟合激波局部中心只用几何笔画，不以计算激波为目标。原有几何配准未变。
3. 比较图的激波侧分支从该侧端点起画，以减少虚线末端空档造成的视觉截断。其他分支方向和线型风格维持原约定。此前修正的出口段保留。

除三个截短的参考末段及激波短接段外，保留的原参考坐标逐点一致。红色计算场未修改，未对其等值线施加平滑；局部红线仍按原网格内插绘制。近壁扫描黑带中的单条参考等值线不能据此恢复，所以该处不应宣称完成了逐线定量比较。

原图叠加：`temperature_wall_native_corrected_review.png`、`temperature_shock_native_corrected_review.png`；比较图为 `cylinder_temperature_threeway_local_corrected_preview`，以及 `wall_local_corrected`、`shock_local_corrected` 局部预览，均在 `figures_new/short_completion`。

数据及修订区间见本目录 `crossvalidation.json`、native NPZ、共同坐标 CSV/NPZ；独立保真和导出检查见 `checks.json`。脚本为 `revision/review_temperature_wall_and_shock.py`、`plot_temperature_local_corrected.py` 和 `audit_temperature_local_review.py`。扫描像素距离仅用于描线核查，不能作为 CFD 误差或实验不确定度。未替换正文或论文 PDF，未启动生产计算。
