# CPC v4 返修工作约定

- 用户于2026-11-25指定：本次及后续论文返修相关修改、补充计算脚本、结果、图表、回复信和投稿材料均保存于 `F:\article\博士\cpc\cpc_v4`。
- `F:\article\博士\cpc\cpc_v3` 是只读对照基线，不在其中修改、覆盖或清理文件。
- 主稿入口为本目录的 `cpc_new_CPCstyle_CPC_v4.tex`；原有图片放在 `Figure/`，新增或重绘图片先放 `figures_new/`。
- 审稿原文在 `review/review_original.pdf`，中文计划和逐条任务表在 `revision/`。
- 代码修改应在 `code/` 内的独立返修副本进行，先记录原始仓库提交号及文件校验；不得直接修改外部LASTFit基线。
- 用户进一步明确：所有代码审计与修改仅以`https://github.com/zzc-thu/LASTFit/tree/dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13`为基准。本地外部仓库HEAD不得作为返修起点，也不得把其后修改混入。完整未修改快照在`code/LASTFit_dd59ee8e59a3_baseline/`；将来修复须从此快照另建工作副本并记录相对补丁。
- 当前v4已完成首轮文本与公式修订，以及dd59基准的出口／极轴统一修复和13组原生Taylor验收；生产补算和原科学图片尚未重算，仍未完成审稿要求的全部验证，不是最终返修稿。修复状态见code/LASTFit_repair/REPAIR_STATUS.md。
- 2026-11-25旧C02缺陷测量保留在results/C02。用户随后已授权严格修复，最新代码为code/LASTFit_gcl_repair：13组Taylor／780项检查、25组曲线网格、2组直角对照、4组一阶自由来流和4组时间步入口检查通过。新结果在results/C02_repair及results/operator_taylor/acceptance_gcl_04，详见revision/GCL自由来流修复与重新验收报告.md。旧C01代码与结果不覆盖；生产流动、隐式迭代收敛、幅相／反射／性能仍待补算，不能据本次局部算子验证宣称全文返修完成。
- 用户要求：相对v3原文章逐处标记新增、删减和修改，不能把整段中保留的原文也标红；新增/替换词句标红，保留原文为黑色。删除文字以红色删除线显示或在对应的详细修订对照中标记；公式/结构重写须保持LaTeX语法完整。后续每轮继续维护修改记录，不得生成未标红的新正文。
- 对照源文件为`review/cpc_new_CPCstyle_CPC_v3_baseline.tex`。`revision/apply_text_revision.py`仅用于重建首轮修订；后续人工修改后不得直接重跑覆盖新修订。
- 编译主tex期间不得同时写入它。冻结源文件后顺序编译，完成交叉引用检查及PDF渲染核对后再交付。
- 先检查网格和输入文件，再启动正式计算；运行必须记录版本、参数、网格、时间步、采样窗口、残差及异常值。
- 审稿人的疑问先核实，不自动认定为事实；源码静态发现、运行验证、分析建议和已完成修改须明确区分。
- 不虚构补算结果、误差斜率、性能、文献、图表编号、编辑要求或已完成的修订。
- 2026-11-25最新论文交付为`output/pdf/manuscript_v4_pointwise_revision.pdf`（43页）及`output/LASTFit_CPC_v4_Pointwise_LaTeX_Source.zip`；见`revision/pointwise_paper_delivery.json`。新增/替换仍为词句级红字；完整审稿进度为18/31，另11项部分完成、2项主要待长算。以`revision/审稿意见完成进度_红字版.html`及`reviewer_progress.json`为当前状态，旧阶段报告按历史记录读取。
- 最新默认代码仍为`code/LASTFit_implicit_repair`，不是L08实验控制副本。`code/LASTFit_outlet_control`仅恢复旧出口目标压力，生产源相对默认版本只差`Unified_Primal.f90`和自动再生成的切线，4配置/240项附加短测通过；它不应替代默认正确目标求解器。其控制来源及补丁见`CONTROL_MANIFEST.json`和`outlet_target_only.patch`。
- 用户要求长算“一case一文件夹”，已在`Long_Calculation_Cases/`准备33个目录（7个可选）。只完成静态输入/依赖/脚本准备及有限零步短检查，未启动生产长算，不得把空RESU目录或example验收JSON当作收敛基流。先验收共同基流，脚本再将精确同版本、网格和分区的文件传给子case。
- 补算包中Linux兼容性脚本仅对独立构建副本加入MPI_Bcast泛型接口和规范Makefile依赖；未作Linux原生编译/运行验收，也未替换当前Windows检查二进制。优化构建及总MPI作业峰值内存仍须目标平台验证。旧频率、历史帧和FFT继续冻结；新抛物前缘补算步长由真实初始CFL界保守细化，仍需在已收敛基流后复核。
- 返修仅以当前提供的1份4页审稿报告为依据；尚未提供编辑决定信、截止日期和其他审稿意见。
- 2026-11-26当前交付覆盖上述旧入口：`output/pdf/manuscript_v4_reused_results.pdf`（45页）、`output/LASTFit_CPC_v4_Centerline_Calibrated_LaTeX_Source.zip`，匹配关系见`revision/reused_results_paper_delivery.json`。正文及既有图注均按词句标红，保留词黑色；原始23个Figure文件与频率/旧帧/FFT不变。
- 图4(c)当前在第21页，使用Zhong图16下半幅全部14级的可辨线段，补足回折及出口分支；两组共享(x−x_n)/R=-0.54至1、y/R=-2.70至0。按壁面、驻点轴及出口一次几何标定，不逐线对齐；文字遮挡的短缺口只按邻接参考段插接，近壁混并黑带不从计算结果补画。新脚本为extract_temperature_full_reference.py及plot_temperature_full_comparison.py，旧rebuild_temperature_comparison.py仅历史五级版本，不得重跑覆盖当前图。图4(b)新增Kopriva图8的归一化热流与8个可辨实验点，约0.8%仅为数值热流形状比较，非绝对热流/实验误差。旧混合上下半幅的脱体距图像估值撤回；R1.9b仍部分完成。
- Li图3压力参考已按原生位图实线及两面板独立刻度重新提取，逐线重建后相减；计算压差使用原共同站位且未滤波。旧粗提取的18.42%撤回；当前61个评价站位MAE=0.0300、RMS=0.0359、范围归一化差异约2.6%，不将读图精度当实验不确定度。
- 当前审稿进度为19项完整完成、10项部分完成、2项主要待长算。中文逐条回复在`revision/已完成审稿意见逐条回复_中文.md`及`output/pdf/已完成审稿意见逐条回复_中文.pdf`；原31条审稿引文SHA保持不变。
- 当前只认`Long_Calculation_Cases/Required_20261126`中的11个case：3个圆柱网格、5个抛物前缘基流/三幅值NS/LNS、3个攻角钝锥三维基流/NS/LNS；旧33目录仅历史备选。新包采用`code/LASTFit_portability_repair`检查构建，其数学源与默认隐式修复一致，只另修Read_Para接口和Makefile依赖。11包静态完整性/基流契约/成对时间步及禁止启动门槛验证通过，仍无生产运行或真实基流验收；Linux原生及性能未验收。

- 2026-11-26温度图最新修正：前版以粗壁面线内边缘标定产生整体偏移，现改用可分辨壁面/出口笔画中心线及驻点轴独立拟合。当前归一化文件为inputs/reference_comparison/zhong1998_wall_centerline_registration.json，壁面中心线RMS约0.38源像素；calibrate_temperature_wall_centerlines.py仅使用原图几何，未使用计算等值线。旧lower_geometry_registration.json只用于原始笔画排除掩膜。17组参考像素曲线及计算场NPZ与旧Full_Contours源包逐字节相同；图4仍在第21页。所有长算未启动。

- 2026-11-26作者确认最终预览后，本轮入口为`output/Revision_20261126_Approved_Figure`及`revision/current_delivery.json`，覆盖上述旧论文/图4(c)/源包入口。主PDF为`output/pdf/manuscript_v4_approved_figure_revision.pdf`，45页；图4(c)第21页采用本文、上半幅谱方法、下半幅五阶方法三组参考。正文披露各遮挡段重建来源，仅作定性展示。词句级红字和删除对照保留；31项中文逐条回复及进度同步，19完成/10部分/2主要待算，11case均未启动。匹配源ZIP为`output/LASTFit_CPC_v4_Approved_Figure_LaTeX_Source_20261126.zip`，独立解压三遍编译及逐页文本核对通过；不得重跑旧发布脚本覆盖。

- 2026-11-26按作者最新要求：图8已恢复原网格和原云图，完整U/P色标保留，原图像素不变。新主PDF为`output/pdf/manuscript_v4_original_cone_restored.pdf`（46页，图8在第27页），源包及校验见`revision/current_delivery.json`。图9暂未替换；实际5度的Git代表性场已找到，但无完整稳态收敛接受证据，本机四步短测不可冒称稳态；详见`results/five_degree_cone_search/搜索结论_中文.md`。本轮只恢复图片和做只读搜索/后处理，没有运行求解器或长算，没有更换dd59代码基准。有效审稿进度18/11/2，旧回复PDF是历史快照。


2026-11-26最新入口：`output/Revision_20261126_Nose_Domain`，`revision/current_delivery.json`。图8保持原图，图9只用30×101×40圆头段实际范围；61点误差评价限0.05≤s/r_n≤1.45。红字论文、31项中文回复、18项完成子集、进度及独立编译通过的源包同步。状态18完成/11部分/2主要待算；11个case未启动；原生产Config及完整历史仍待核实；历史频率/帧/FFT不变。Git同步分支`revision/cpc-v4-nose-20261126`，基于dd59，src为已验收隐式/时间/GCL修复加两项构建兼容修改，Linux原生尚未验收。


2026-11-26后续问题的最新合并建议：网格收敛、三幅值和三维极轴响应集中HIFiRE，7个核心case；旧A/B/C共11目录保留为历史准备，不默认启动。见`revision/LNS_HIFiRE可行性与当前待补计算_20261126.md`。新网格与输入待冻结，尚无新增结果，不改历史频率/帧/FFT。


## 当前运行优先级：圆柱三网格

2026-11-26作者已授权长算、优先本任务内存，并指定先用圆柱51×31×20、101×61×20、201×121×20做网格无关性验证。三个初场已从保存的中网格收敛场插值/重分区生成，使用当前优化修复版继续至真实验收；不是从冷场重算。实际包为`Long_Calculation_Cases/Optimized_20261126`（含后续备选共16目录），进度在`results/cylinder_grid_convergence_20261126`，详情见`revision/圆柱三网格执行说明.md`。上述“所有长算未启动”和“7个HIFiRE核心case”为历史状态，已被本项覆盖；不得并行启动多个续算控制程序。当前方程算子未改，仅新增稳态最终保存；原始代数边界PDE残差与独立自由度稳态范数分开，边界约束和激波量分别验收。图/论文只在三网格真正收敛后补写结果并逐词标红；当前18/11/2审稿状态不因准备/先导运行增加。

## 2026-11-27最新要求与修正版入口（覆盖上面的旧串行安排）

- 仅粗、细网格继续求解；原中网格按作者指定保留，不重新时间推进。Git原生场已逐值核实为本文温度/热流的已有数据源，历史壁压曲线是独立存档，不冒称同一快照。中网格不具有本次修复算子重新验收证明，不据此声称严格同算子的三网格阶次或GCI。
- 作者明确授权粗细同时续算：各4个MPI进程、单线程，分别绑定不同物理核心。唯一总控为`revision/run_cylinder_parallel_study.py`，它协调两个单case工作程序；不能额外再启动一套重复控制程序。实际算例位于A01/A03的`parallel_np04`，均从中网格插值的原生文件续算；已经完成的步数不抛弃。
- 当前代码为`code/LASTFit_projected_implicit_repair`。修复生产隐式系统的代数边界行：RHS与矩阵向量乘积一致选择独立行，通用GMRES核心、原始非线性/AD源与物理边界条件未改。输入显式采用40维、4次重启，线性容差仍0.1；默认输入仍10维、2次重启。最终13配置、234项阈值检查、12项MPI比较通过，独立Taylor余项二阶下降；详见`revision/GMRES_current_audit_checks.json`。
- 最终优化构建和诊断程序的SHA在`revision/active_solver_build.json`。64 MB/rank缓冲区及容量检查通过1/4进程真实输出汇聚检查。旧父版与历史检查点保留。
- 粗细真正验收后自动生成与保留中网格的物理坐标对比及论文/中文回复红字草稿，仍须视觉核对。准备、有限步测试与续算中间结果不能计作已完成网格验证。历史频率、帧和FFT不变。
