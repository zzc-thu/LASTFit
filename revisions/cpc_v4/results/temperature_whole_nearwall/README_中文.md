# 近壁整段位置与过渡核对

本轮同时核对上下半幅的源图位置，不再仅调整绿色线入口斜率。

- 上半幅 Kopriva 的八条近壁线重新沿原始笔画读取中心，对前约65个源像素的局部坐标作平滑的小幅法向修正。只使用这幅原图，不用下半幅或本文计算线来校正位置。
- 下半幅 Zhong 中四条被字符覆盖的近壁线，在清晰重叠区估计与上半幅同温度级之间的实际径向偏移，并据此重建缺测部分的整段位置和曲率。偏移来自下半幅清晰笔画，不通过减小本文计算误差确定；接入清晰下半幅线段使用五次平滑权重完成整段过渡。
- 两组参考线在相同壁面角范围显示。上半幅少量超出其可辨末端的延续由该幅自身近壁厚度趋势给出；这些段同样明确标记，未当作新读到的原图线段。

重要的证据边界：下半幅遮挡区采用了上半幅形状与清晰区实测相对偏移的共同信息，因此不能把这部分当成两种参考方法的独立验证，更不能用它们接近本文结果来计算验证误差。原图清晰区可以独立核对。主比较图已用浅色并在图例注明 `Pale: reconstructed`；共同坐标 CSV 的 `support_kind` 区分 `obscured_paired_source_reconstruction`、`obscured_own_source_continuation` 和可辨区。

模型和位置检查见 `crossvalidation.json` 的 `whole_nearwall_repairs`；早期 `nearwall_completion_repairs`、`directional_nearwall_repairs` 等字段保留历史，不是本轮这些区间的当前模型。源图对照三列依次为原图、上一版、本轮，文件 `figures_new/short_completion/temperature_whole_nearwall_source_positions.png`。整图文件名含 `whole_nearwall`，当前入口在 `revision/temperature_figure_current_preview.json`。

脚本为 `revision/review_temperature_whole_nearwall.py`、`plot_temperature_whole_nearwall.py` 和 `audit_temperature_whole_nearwall.py`。独立检查核对清晰区位置误差、未修订分支一致性、无新交叉、原图/计算场/正文哈希及导出文字边界。像素误差仅是描线位置检查，不是 CFD 误差或实验不确定度。

计算场未改动，论文 PDF/LaTeX 尚未替换，未启动计算。当前仅为带重建标记的绘图预览。
