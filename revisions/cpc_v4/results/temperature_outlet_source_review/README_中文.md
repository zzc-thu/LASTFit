# 出口参考线逐条原图核查

本轮只修改参考文献上半图（Kopriva）的三个蓝色出口头部：T/T∞=5.00、4.75、4.50。5.25 同时放大核查但未改动；其他 29 个参考曲线分支、下半图 Zhong 参考线、几何配准和计算场均保持原值。

`figures_new/short_completion/blue_outlet_native_individual_review.png` 为四行原图/修正描线对照；同目录 `blue_outlet_native_T*_review.png` 分别给出原图、旧描线和修正描线。背景保持原始像素方向，不进行形变配准，也不在诊断图中加入计算曲线。

原先 5.00 的局部描线受像素锯齿影响出现小幅 S 弯。新的单段三次样条按清晰笔画的位置和宽区间走向约束，允许各条曲线按原图逐渐转向，未拼接水平直线、未规定出口切线为零，也未使用计算场作为拟合目标。扫描图线宽、锯齿和文字遮挡限制了可识别精度，描线不代表比原图更精确的数据。

`crossvalidation.json` 中 `native_head_review_repairs` 为修正区间的当前模型；继承的旧模型字段仅保留处理历史。`reference_curves_common_coordinates.csv`、同名 NPZ 和两组 native NPZ 为本轮导出数据。上下半图独立处理，不平均或拼接为一条参考线。

`checks.json` 记录 12000 点方向/曲率抽检、未改分支的逐点一致性、源图/计算场/正文文件哈希和导出文件哈希。像素位置误差仅是描线检查，不是 CFD 误差或文献实验不确定度。小型约束拟合验证了可行性，未宣称所有求解均达到最优收敛。

处理脚本：`revision/review_blue_outlet_on_source.py`；出图：`revision/plot_temperature_threeway_reviewed.py`；独立检查：`revision/audit_blue_native_head_review.py`。本轮仅生成预览和可追溯数据，未替换论文 PDF/LaTeX，未启动生产计算。
