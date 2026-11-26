# CPC v4 返修工作区

2026-11-26最新入口：`output/Revision_20261126_Nose_Domain`，`revision/current_delivery.json`。图8保持原图，图9只用30×101×40圆头段实际范围；61点误差评价限0.05≤s/r_n≤1.45。红字论文、31项中文回复、18项完成子集、进度及独立编译通过的源包同步。状态18完成/11部分/2主要待算；11个case未启动；原生产Config及完整历史仍待核实；历史频率/帧/FFT不变。Git同步分支`revision/cpc-v4-nose-20261126`，基于dd59，src为已验收隐式/时间/GCL修复加两项构建兼容修改，Linux原生尚未验收。


最新扩大搜索找到30×101×40圆头段候选，与文献比较较好，但只到s/r_n=1.4835，准确生产配置和完整收敛历史仍待补齐；[核对结论](results/five_degree_deep_search/扩大搜索结论_中文.md)、[预览](figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.png)。论文及图9本轮未改，未启动计算。

最新原图恢复稿：[46页红字论文](output/pdf/manuscript_v4_original_cone_restored.pdf)，图8位于第27页；[匹配源包](output/LASTFit_CPC_v4_Original_Cone_Restored_LaTeX_Source_20261126.zip)，已独立编译核对。图9未替换，5°候选尚无完整收敛证据，见[本机及Git搜索结论](results/five_degree_cone_search/搜索结论_中文.md)。以下旧入口为历史记录。

本轮钝锥图复核：原图恢复及比较诊断见[预览说明](results/cone_reference_correspondence/核对说明_中文.txt)。已确认归档三维场半锥角7°，Li文献为5°；旧稿钝锥同构型验证及误差解释需修正，R1.9a重新列为部分完成，有效进度暂按18完成/11部分/2主要待算。此前论文和回复PDF保留为上一轮记录，本轮尚未替换，不能据旧版的完成标记直接投稿。没有启动长算。

最新整理入口：[2026-11-26论文及回复](output/Revision_20261126_Approved_Figure/README_先读.txt)，匹配校验见[当前交付清单](revision/current_delivery.json)。

当前论文：[45页红字稿](output/pdf/manuscript_v4_approved_figure_revision.pdf)、[匹配LaTeX源包](output/LASTFit_CPC_v4_Approved_Figure_LaTeX_Source_20261126.zip)、[逐字修订对照](revision/逐字修订对照.html)。只将新增/替换词句标红，保留文字为黑色；删除在HTML中用红色删除线记录。

审稿31项：**完整完成19项、部分完成10项、主要待长算2项**。详见[中文31项逐条回复PDF](output/pdf/审稿意见逐条回复_中文修订稿.pdf)、[红字进度PDF](output/pdf/审稿意见完成进度_红字版.pdf)、[HTML](revision/审稿意见完成进度_红字版.html)和[逐条任务表](revision/审稿意见逐条任务表.csv)。仍是返修工作稿。圆柱补入热流比较，但审稿明确建议的温度剖面/脱体距外部定量参考尚缺，R1.9b仍为部分完成。

## 本轮已有结果补入正文

- 原压力图、原表及0.147%数值参考比较不变，追加既有47个数值参考点的最大点差0.006776及74.40°位置。图4(b)对比Kopriva图8谱方法归一化热流和8个可辨认实验点；数值热流形状RRE约0.8%，不声称实验吻合或绝对热流误差。
- 图4(c)采用作者确认的三组温度等值线：本文、上半幅Kopriva谱方法和下半幅Zhong五阶方法。两半幅独立按壁面/出口笔画中心及驻点轴标定；共同范围为(x−x_n)/R=-0.54至1、y/R=-2.70至0。所有参考线位于实体之外；正文逐项披露近壁、标签及出口遮挡段的重建，这些段仅作展示，排除于独立定量验证。原101×61计算节点不变，16倍双线性细分仅改善显示。
- 图9(c)比较迎风减背风压差与Li参考。文献两幅图独立刻度标定、逐线重建后相减；本方法用原始共同站位，未滤波。61个评价站位MAE=0.0300、RMS=0.0359、范围归一化差异约2.6%；旧粗采样18.42%撤回。读图精度不当作实验不确定度。
- HIFiRE明确排序帧序号时间、双递增文件编号及E-4相对窗口；不把相对标签冒称绝对起点，不声称下游周期化。输入频率、旧帧及FFT均未改。
- 补充39个原生输入短检查及GNU Make干运行的实际范围；Linux原生环境及优化性能未冒称通过。

## 当前长算包：11个case，均未启动

**当前只认[Required_20261126/README_先读.md](Long_Calculation_Cases/Required_20261126/README_先读.md)和[case索引](Long_Calculation_Cases/Required_20261126/case索引.csv)。** 旧33目录及旧计划保留为历史备选，不能批量默认执行。

1. 圆柱三网格稳态3个case，作为唯一空间收敛家族。
2. 紧凑抛物前缘共同基流、三个NS幅值及一份LNS，共5个case。
3. 攻角1°钝锥三维共同基流和NS/LNS，共3个case。

每个case有独立输入、原配置、修复源包、检查版程序、构建与运行/验收脚本和分析约定。中网格圆柱、抛物前缘与三维钝锥父case已暂存旧重启作初值，未伪造accepted_baseflow；子case必须等真实基流验收才能接收同一份数据。所有Run门槛仍阻止未验收启动。

出口影响先短查实际分支再定是否增加旧目标长对照；dt/2、dt/4及额外完整计时按证据触发。本轮未调用MPI、Preflight、Pilot或Run。条件项和复用依据见[范围复核](revision/重新定位_必要补算与结果复用.md)。

## 代码与验证范围

唯一基准为dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13。核心数学修复仍以code/LASTFit_implicit_repair及原Taylor/GCL/时间短测为依据；当前11-case包采用code/LASTFit_portability_repair的接口修复检查构建，生产源只额外改变Read_Para和Makefile，未改变非线性/AD数学源。检查构建不作为性能数据。

code/LASTFit_outlet_control只是旧目标压力实验控制，不替代正确目标默认求解器。历史版本和既有交付不覆盖；本轮匹配关系见revision/current_delivery.json。


2026-11-26后续问题的最新合并建议：网格收敛、三幅值和三维极轴响应集中HIFiRE，7个核心case；旧A/B/C共11目录保留为历史准备，不默认启动。见`revision/LNS_HIFiRE可行性与当前待补计算_20261126.md`。新网格与输入待冻结，尚无新增结果，不改历史频率/帧/FFT。
