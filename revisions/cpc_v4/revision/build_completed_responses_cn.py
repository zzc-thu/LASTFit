"""Chinese pointwise replies for genuinely completed whole comments only."""
from pathlib import Path
import json,hashlib,html
R=Path(__file__).resolve().parents[1];D=R/'revision'
progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf-8'))
assert progress['counts']==dict(complete=19,awaiting_figure_QA=0,partial=10,long_compute_hold=2)
q=json.loads((D/'reused_results_pdf_checks.json').read_text(encoding='utf-8'))
assert q['visual_review_status']=='PASS' and q['tex_sha256']==hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest()
body=(D/'manuscript_reused_results_clean.tex').read_text(encoding='utf-8')
replies={
'R1.1b':('已统一非线性与LNS的离散原函数及边界分支',
'我们已以指定提交dd59ee8e59a3为唯一基准，将非线性入口与AD切线统一到共享原函数，统一出口、极轴、动网格几何和激波动力学处理，并补齐可执行的AD再生成流程。新增13组原生Fortran/MPI配置，分别扰动流场、激波高度和速度，检查内部、壁面、出口、极轴及激波加速度。780项方向/区域判据全部通过，显示所测光滑分支上的一阶增量和二阶Taylor余项。正文也明确区分历史流动数据与修复算子的验证，未将局部Taylor测试写成生产响应验证。',
'第3.3、3.4及3.6节；第4.1.1节与表中的原生Taylor结果；附录C。',['780','shared primal']),
'R1.1d':('已在附录C给出正文承诺的一致性判据',
'我们已补齐附录C中的状态向量、原函数、切线方向和Taylor误差定义，分别说明未减切线的一阶增量与减去切线后的二阶余项，并列明残差和激波加速度的评价方式。第4.1.1节给出了步长序列、拟合区间及验收范围，正文指向附录C的说明现与实际内容对应。',
'第3.6节、第4.1.1节及附录C的线性化一致性定义。',['eq:taylor-criteria','1.8']),
'R1.1f':('已说明LF耗散系数的可微处理及其切线',
'我们已将修复版使用的空间常量、光滑全域LF谱界及平滑参数δ=0.05写入正文。系数随每次状态和几何评价重新计算，其状态、几何和MPI归约依赖均进入AD切线，并非冻结耗散系数。正文区分了该修复与历史算例原有离散，并说明所测分支的一致性及尚未由短测证明的生产精度和成本。',
'第3.3节的光滑谱界定义；第4.1.1节的对应Taylor覆盖。',['eq:lf-global','0.05']),
'R1.2a':('已补充离散GCL、守恒度量及自由流保持验证',
'我们已补充空间余因子、离散映射体积和网格运动通量的一致构造，并统一用于非线性及AD原函数。新增规则/极轴、静止/运动网格和1/4-rank组合测试，比较离散度量恒等式、时间GCL及均匀守恒量漂移。在相容边界的无黏自由流测试中，最大状态漂移为2.220×10⁻¹⁵。正文明确，这些几何与自由流结果不代替黏性生产算例的空间网格收敛研究。',
'第3.2—3.3节、第4.1.2节和附录D。',['2.220','app:gcl-metrics']),
'R1.4a':('已补齐HIFiRE的长度和量纲约定',
'我们已明确HIFiRE几何采用L_ref=1 m，并给出坐标、表面距离、时间和压力与有量纲量的关系。因此输入鼻半径0.00095对应0.95 mm，参考Re=10.2×10⁶对应相同数值的单位雷诺数。图中标为x(mm)和s(mm)的量是有量纲距离，正文同时解释为便于阅读省略星号。',
'第3.1节及第5节HIFiRE参数和尺度说明。',[r'L_{\rm ref}=1','0.00095']),
'R1.4b':('已区分强迫频率、旧分析频率与输出时间轴',
'我们已按代码相位关系明确：M∞=6、k∞=3700时，输入强迫频率为687.01884；666.66667是旧有限窗口分析保留的频率，二者不能用未经证实的时间单位换算等同。输出时间定义为排序后的帧序号乘保存间隔；两个写出器对共享计数器的递增解释了编号隔二，并不意味着保存间隔加倍。正文补充E-4的45帧及其相对窗口。按照作者当前安排，旧输入、帧及FFT未重处理；本条回复仅说明已纠正频率和时间约定的表述。',
'第5.2节Fast-Acoustic Receptivity开头的频率与帧时间说明。',['file-order coordinate','45-frame']),
'R1.5':('已统一压力尺度及快声波幅值定义',
'我们已区分求解器压力p/(ρ∞U∞²)、按p∞归一化的压力，以及压力系数Cp。快声波在求解器压力尺度下的幅值为ε/M∞，相对p∞的幅值为γM∞ε，避免将两式混用。抛物前缘图5的压力明确写为p/p∞，并说明Mach 15时相对求解器压力的换算因子为315；其他图及正文按各自定义说明。',
'第3.1节、强迫定义、第4.3节及图5图注；第5节的压力尺度说明。',['315','eq:cp']),
'R1.7':('已补齐差分、边界闭合、黏性离散和特征矩阵定义',
'我们已给出七点差分系数族：正、负分裂通量分别采用α=-6与+6，中心一阶导数采用α=0。正文列出物理端点附近三组四阶闭合系数。黏性项说明为先构造笛卡尔速度/温度梯度及黏性通量，再对变换后的通量求导，而非另用未说明的直接二阶模板。附录B已按变量顺序校正Jacobian及相关项，并定义原来缺失的法向长度和归一化分量。',
'第3.3节差分系数与黏性项段落；附录B。',['fd-closures','fourth-order first-derivative']),
'R1.9a':('已补迎风—背风压差与Li参考的直接比较',
'我们已在图9(c)新增迎风面减背风面的压力差，并与Li等参考曲线的对应压差直接比较。针对原提取不够精细的问题，重新从原文图3的原生位图提取实线，区分另一shock-fitting程序的空心圆，并用每个面板自己的主刻度独立标定。文献两侧压力分别重建后相减；本方法使用原始共同物理站位，未对差值滤波。61个共同评价站位上的MAE为0.0300、RMS为0.0359、范围归一化差异约2.6%，重建分辨率变化对应约2.6%—2.7%。正文说明单源像素约对应0.054压力增量，下游微小差别应结合图像分辨率理解，不作为实验不确定度。旧粗采样得到的18.42%已撤回。',
'第4.4节壁压比较段落、图9(c)；原图、标定和逐线重建见primary_reference_comparisons与reference_reextraction。',['0.0359','fig:cone_asymmetry']),
'R1.M01':('已补充并明确三维shock-fitting及隐式方法的既有贡献',
'我们已在引言和相关方法比较中明确Zhong和Dong的三维五阶shock-fitting椭圆锥研究，以及Chen和Fu的隐式收敛加速和线松弛工作。LASTFit的贡献改为相应Fortran/MPI软件实现及非线性、时间域LNS和激波运动耦合的组织，避免把已有三维或隐式方法写成本文首次提出。',
'第1节引言及表1；第3节的方法来源引用。',['Three-dimensional high-order shock-fitting predates']),
'R1.M02':('已统一自由来流Mach数及局部法向Mach记号',
'我们已统一自由来流Mach数M∞的记号，并区分局部法向Mach数和相对运动激波/网格的法向速度。状态方程、黏性与导热系数及激波关系中的相应符号已逐处核对，避免同一物理量使用不同名称。',
'第3.1—3.4节及相关附录的状态方程、尺度和法向关系。',[r'M_\infty']),
'R1.M03':('已补黏度常数单位并统一Sutherland常数',
'我们已给出Sutherland黏度公式中μ₀的有量纲单位kg·m^(-1)·s^(-1)·K^(-1/2)，并明确S*=110.4 K及S=S*/T∞*。这些值与指定基准实现一致。',
'第3.1节黏度及导热系数定义。',['110.4','K^{-1/2}']),
'R1.M04':('已区分激波高度、总焓和壁面法向距离',
'我们已分别使用H表示沿网格法线的激波高度、H_tot表示总焓、g(η)表示网格分布函数，并将h保留为从壁面起算的壁面法向距离。相应定义和图轴说明已同步，避免符号复用造成误解。',
'第3.2节、第5.1节壁面法向剖面说明及附录A。',[r'H_{\rm tot}',r'g(\eta)']),
'R1.M05':('已明确图3收敛监控量的实际范数',
'我们已按代码给出更新量监控公式：对各rank拥有的内部点求绝对更新均值，再对rank平均，分别监控密度和总能量密度。正文说明该量没有体积权重，也未除以初始值；显式情况含时间步加权的阶段更新，隐式情况使用接受的修正量。图3及图注改称更新量历史，并说明它不是真实方程RHS范数，也不能单独证明墙钟加速。',
'第3.5节更新量公式及图3图注。',['eq:update-monitor','neither volume weighting']),
'R1.M06':('已说明抛物前缘参考Re及可重建的量纲参数',
'我们已明确6026.6是基于L_ref=0.1 m的参考Re，对应单位雷诺数6.0266×10⁴ m⁻¹。在明确R*=287.05 J·kg⁻¹·K⁻¹及原黏度定律的前提下，给出一致重建的U∞*=4177.345 m/s、ρ∞*=1.859292×10⁻⁴ kg/m³和p∞*=10.3000 Pa。正文指出这是量纲解释，不冒称已恢复历史生产输入。',
'第4.3节几何和流动条件后的量纲解释段落。',['10.3000','287.05']),
'R1.M07':('已使图5覆盖表中全部比较区间',
'我们已从已有原始压力和涡量曲线重绘图5，四个面板统一显示-1≤x≤1.5，覆盖表列比较范围。误差仍只在可靠、单值的参考重合区间内计算；没有为了扩展图轴而外推曲线或增加虚构数据。',
'第4.3节、图5及相邻误差表。',['All four panels display',r'-1\le x\le1.5']),
'R1.M08':('已统一图5四面板的曲线颜色与线型含义',
'我们已在图5所有面板中固定蓝色为壁面、红色为激波后采样线，并统一相应线型和图例。压力、涡量及其导数面板不再互换配色含义。',
'图5(a)—(d)及图注。',['Blue denotes the wall and red the post-shock']),
'R1.M10':('已修整图12温度坐标并保留原始剖面点',
'我们已用可恢复VTS剖面的原始采样值重绘图12，保留全部点及实际壁面站位，只将温度坐标范围和主刻度调整为便于阅读的圆整数值，并统一字号、线宽和图例。未通过平滑或替换数据改变剖面。',
'图12(d)—(f)及其图注；原始profiles.npz和站位元数据。',['hifire_normal_profiles','0.224']),
'R1.M11':('已纠正图13(a)包含启动过程的表述',
'我们已删除把从相对t=0开始的整段壁压记录称为晚时历史的措辞，在图13(a)图注及正文说明它包含启动过程。第5.2节同时区分相对帧时间与绝对强迫起点，未据此声称整个下游已达到周期状态。',
'第5.2节关于壁压时序的段落及图13(a)图注。',['including the startup interval','absolute forcing start time'])}
completed=[x for x in progress['entries'] if x['state']=='complete']
assert set(replies)=={x['ID'] for x in completed},set(replies)^{x['ID'] for x in completed}
records=[]
for item in completed:
    title,reply,location,needles=replies[item['ID']]
    for needle in needles:assert needle in body,(item['ID'],needle)
    records.append(dict(ID=item['ID'],concern_cn=item['concern'],original=item['original'],title=title,reply_cn=reply,location=location,evidence=item['evidence']))
intro='本文件对应当前红字工作稿，只将19条完整完成的意见写为已修正。另10条部分完成及2条主要待补算，单独列出，不能视为完整修回信。编号沿用工作区对原审稿报告的拆分；图、表和章节指修改稿。'
md=['# 已完成审稿意见逐条回复说明（中文）','',intro,'','感谢审稿人的细致意见。我们已对下列条目逐项修改，具体说明如下。','']
def tx(s):
    pairs={'\\':r'\textbackslash{}','{':r'\{','}':r'\}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','^':r'\textasciicircum{}','~':r'\textasciitilde{}'}
    return ''.join(pairs.get(c,c) for c in s)
tex=[r'''\documentclass[UTF8,a4paper,10pt]{ctexart}
\usepackage[margin=20mm]{geometry}
\usepackage{fontspec,xcolor,hyperref}
\setmainfont{Times New Roman}
\setCJKmainfont[AutoFakeBold=2]{SimSun}
\setCJKmonofont{SimSun}
\hypersetup{colorlinks=true,urlcolor=blue}
\urlstyle{same}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\begin{document}
\begin{center}\Large\bfseries 已完成审稿意见逐条回复说明（中文）\end{center}
''',tx(intro)+r'\par'+'\n']
for item in records:
    ident=item['ID'];md+=['## '+ident+'：'+item['title'],'','**审稿意见要点：** '+item['concern_cn'],'','**回复：** '+item['reply_cn'],'','**修改位置：** '+item['location'],'','**证据：** `'+item['evidence']+'`','',
      '<details><summary>审稿原文（保持原样，供核对）</summary>','',item['original'],'','</details>','']
    tex += [r'\subsection*{'+tx(ident+'：'+item['title'])+'}\n',r'\textbf{审稿意见要点：}'+tx(item['concern_cn'])+r'\par'+'\n',r'\textbf{回复：}'+tx(item['reply_cn'])+r'\par'+'\n',r'\textbf{修改位置：}'+tx(item['location'])+r'\par'+'\n',r'{\small 证据：\texttt{'+tx(item['evidence']).replace('/',r'/\allowbreak ')+r'}}\par'+'\n']
md += ['# 部分完成条目：只说明已落实子项，不写成整条完成','']
tex += [r'\section*{部分完成条目：只说明已落实子项}'+'\n']
for item in progress['entries']:
    if item['state']!='partial':continue
    md+=['## '+item['ID']+'：'+item['concern'],'','已落实：'+'；'.join(item['completed']),'','仍待完成：'+'；'.join(item['remaining']),'']
    tex += [r'\subsection*{'+tx(item['ID']+'：'+item['concern'])+'}\n',tx('已落实：'+'；'.join(item['completed']))+r'\par'+'\n',tx('仍待完成：'+'；'.join(item['remaining']))+r'\par'+'\n']
md+=['# 主要补算条目','', 'R1.1a：两站位NS/LNS定量比较和原差异来源；R1.2：实际流动网格收敛。当前11-case包均未启动；温度剖面/脱体距定量参考缺口和Linux验收未列为已完成。','']
tex += [r'\section*{主要补算条目}'+tx(md[-2])+r'\par'+'\n',r'\end{document}']
(D/'已完成审稿意见逐条回复_中文.md').write_text('\n'.join(md),encoding='utf-8')
(D/'completed_responses_cn.tex').write_text('\n'.join(tex),encoding='utf-8')
manifest=dict(readiness='completed_subset_chinese_draft_not_full_resubmission',completed_whole_comments=19,partial_comments=10,major_holds=2,
             manuscript_pdf='output/pdf/manuscript_v4_reused_results.pdf',manuscript_sha256=q['pdf_sha256'],records=records,
             original_quotes_preserved=True,production_runs_launched=False)
(D/'completed_responses_cn.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print('19 Chinese pointwise replies,10 partial updates and2 major holds prepared.')
