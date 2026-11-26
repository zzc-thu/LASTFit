# 保留可辨线段并修正局部过渡

本轮替代上一次以笔画宽度阈值直接截短近壁参考线的预览。依据仍为原文图16的独立上下半幅：上半幅 Kopriva，下半幅 Zhong，不用计算结果作为描线目标，也不更改几何配准。

近壁：恢复上一轮删除的一部分线段。Kopriva 的 5.50 级除了分离的线中心，还利用可辨外侧边缘与相邻清晰笔画的半线宽给出短区间的中心估计；这些观测单列为 `visible_outer_edge_estimate`，权重低于直接中心观测，不将它们冒充清晰可读的原始中心。5.75 和 6.00 级重新拟合末端，使线段沿清晰笔画继续，消除骨架进入粗黑带后产生的反向回钩。没有将整条线延伸至计算壁面。

激波侧：旧交点直接固定了先前插接的高度，导致线段先近乎水平、再突然转向。现在只约束原图激波局部几何，允许交点沿原图激波笔画作小幅调整，由清晰等值线确定位置和方向。每段为连续三次样条，正文侧位置、局部切向和曲率与保留线段估计相接。

出口：使用较长的相邻原始笔画重新拟合七段，避免只改短末端而继承旧过渡。出口切线未设为零，未拼接水平直线。5.00 级 Kopriva 线使用此前独立读图得到的宽区间走向，抑制一个像素量级的局部反向摆动；这项方向约束单独记录，并非由红色计算线决定。5.25 级 Kopriva 线在靠近出口的区间缺少足够可分离中心观测，保留此前基于可见边缘的描线，未用无依据的新拟合替代。

修订和直接/边缘估计观测分别见 `crossvalidation.json` 的 `transition_repairs`。旧模型字段仅作历史；本轮每个修订区间以该字段中的 `source_knots`/`source_controls` 为准。共同坐标 CSV/NPZ 和两组 native NPZ 为本轮输出。`checks.json` 检查读图位置误差、无新交叉、无新闭环、原图/计算场/论文文件哈希及可编辑导出。

三处诊断均为原图、上一版描线、本轮描线三列：`figures_new/short_completion/temperature_{wall,shock,outlet}_retained_source_review.png`；本轮整图前缀 `cylinder_temperature_threeway_source_refined`，另有 wall 和 shock 局部图。脚本：`revision/refine_temperature_source_transitions.py`、`plot_temperature_source_refined.py`、`audit_temperature_source_transitions.py`。

原文 PDF 图16也是这张 568×1265 的位图，并无更清晰的矢量等值线可读取。扫描分辨率限制应保留：不能从粗黑混并区唯一恢复任意长的单条线。本轮像素误差只用于描线核查，不能作为 CFD 误差或实验不确定度。红色计算场未平滑或改值，未替换论文 PDF/LaTeX，未启动生产长算。
