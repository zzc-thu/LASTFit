"""Synchronise all 31 Chinese replies with the approved marked manuscript."""
from pathlib import Path
import json,re,hashlib,html
R=Path(__file__).resolve().parents[1]
D=R/'revision'

def esc(s):
    special={'\\':r'\textbackslash{}','{':r'\{','}':r'\}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_',
        '^':r'\textasciicircum{}','~':r'\textasciitilde{}','∗':r'\ensuremath{\ast}','≪':r'\ensuremath{\ll}',
        '∞':r'\ensuremath{\infty}','ε':r'\ensuremath{\varepsilon}','γ':r'\ensuremath{\gamma}',
        'ρ':r'\ensuremath{\rho}','μ':r'\ensuremath{\mu}','δ':r'\ensuremath{\delta}',
        'Δ':r'\ensuremath{\Delta}','θ':r'\ensuremath{\theta}','ω':r'\ensuremath{\omega}',
        'η':r'\ensuremath{\eta}','ξ':r'\ensuremath{\xi}','ζ':r'\ensuremath{\zeta}',
        '∂':r'\ensuremath{\partial}','∇':r'\ensuremath{\nabla}','≤':r'\ensuremath{\le}',
        '≥':r'\ensuremath{\ge}','≈':r'\ensuremath{\approx}','×':r'\ensuremath{\times}',
        '−':r'\ensuremath{-}','∥':r'\ensuremath{\|}','∈':r'\ensuremath{\in}',
        'ℓ':r'\ensuremath{\ell}','₀':r'\textsubscript{0}','₁':r'\textsubscript{1}',
        '₂':r'\textsubscript{2}','₃':r'\textsubscript{3}','⁻':r'\textsuperscript{-}',
        '¹':r'\textsuperscript{1}','²':r'\textsuperscript{2}','³':r'\textsuperscript{3}',
        '⁴':r'\textsuperscript{4}','⁶':r'\textsuperscript{6}','⁵':r'\textsuperscript{5}'}
    return ''.join(special.get(c,c) for c in s)

PREAMBLE=r'''\documentclass[UTF8,a4paper,10pt]{ctexart}
\usepackage[margin=20mm]{geometry}
\usepackage{fontspec,xcolor,hyperref,longtable,array,needspace}
\setmainfont{Times New Roman}
\setCJKmainfont[AutoFakeBold=2]{SimSun}
\setCJKmonofont{SimSun}
\hypersetup{colorlinks=true,linkcolor=blue,urlcolor=blue}
\urlstyle{same}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\setlength{\emergencystretch}{3em}
\newcommand{\done}[1]{\textcolor[rgb]{0.75,0,0}{#1}}
\begin{document}
'''

def main():
    progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf8'))
    completed=json.loads((D/'completed_responses_cn.json').read_text(encoding='utf8'))
    existing={x['ID']:x for x in completed['records']}
    book=json.loads((D/'review_items.json').read_text(encoding='utf8'))
    quotes={x['ID']:x['原文'] for x in book['items']}
    qhash=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
    assert qhash=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
    assert progress['counts']==dict(complete=19,awaiting_figure_QA=0,partial=10,long_compute_hold=2)
    aux=(R/'tmp/approved_figure_20261126/manuscript_v4_approved_figure/manuscript_v4_approved_figure.aux').read_text(encoding='utf8',errors='replace')
    labels={key:dict(number=num,page=page) for key,num,page in re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{([^}]+)\}',aux)}
    cyl=labels['fig:cylinder_compare'];cone=labels['fig:cone_pressure_compare']
    source=(D/'manuscript_approved_figure_clean.tex').read_text(encoding='utf8')
    for needle in ['5.75','0.4855','sixteen-fold bilinear','upper-half spectral','visual guides','outside the cylinder']:
        assert needle in source,needle
    extra={
      'R1.1a':('两站位LNS—NS比较仍需补算',
        '我们已统一非线性与AD原函数，并在修订稿中区分算子Taylor一致性与实际流动响应一致性。共享算子的13配置、780项短验证不能替代审稿人要求的两站位NS—LNS比较。原3.90%差异来源目前尚无同一收敛基流、时间步和幅值下的成对结果支持，因此没有把这项比较写成已完成。',
        '第3.6节、第4.1.1节及抛物前缘LNS比较部分。'),
      'R1.1c':('补齐时间推进算法，生产时间步与窗口验证待补',
        '我们已修正RK4起步、AB4历史强迫与激波高度扰动的同步推进，并在正文给出相应算法。4组原生时间推进短检查已经通过。正文没有把这些短检查作为实际受迫流的时间步独立性或完整周期采样证据。',
        '第3.6节的时间域LNS推进及抛物前缘受迫响应部分。'),
      'R1.1e':('已完成算子Taylor检验，三幅值响应标度待补',
        '我们已为实际共享原函数的残差和激波加速度补充Taylor检验，并对13配置、780项判据报告结果。修订稿明确区分一阶增量与二阶Taylor余项。至少三个扰动幅值下的生产NS—LNS误差标度尚未得到，不能由算子Taylor结果代替。',
        '第4.1.1节、附录C；抛物前缘生产响应的幅值标度仍待结果。'),
      'R1.1g':('补充三维极轴算子覆盖，三维物理响应待补',
        '我们已补充三维非轴对称极轴及MPI组合的局部算子检查，并明确其验证对象为极轴处理和切线一致性。真正三维、非轴对称基流上的NS—LNS物理响应比较仍需使用匹配基流进行成对计算，修订稿未将局部测试表述为该项验证已经完成。',
        '第3.4、第3.6及第4.1.1节；攻角钝锥成对响应补算目录。'),
      'R1.2':('几何与自由流检查已补，真实流动网格收敛仍待补算',
        '我们已补充离散几何、GCL和相容边界自由流保持检查，并在正文中明确这些检查与实际黏性流场的网格收敛不同。目前尚无同版本算子下的三套收敛黏性网格结果，因此没有报告未经计算的空间收敛阶。',
        '第4.1.2节与附录D；圆柱三网格补算部分。'),
      'R1.2b':('澄清钝锥恢复场与示例网格，解析度研究待补',
        '我们重新核对了可恢复钝锥场的存储范围201×151×41，区分极轴ghost与周期重复后，明确其物理网格为200×151×40。修订稿单独说明了120×151×40分布式示例，避免把不同网格或相近存档当成同一生产迭代快照。鼻部及迎背风壁压的网格独立性仍需实际收敛结果。',
        '第4.4节钝锥算例网格及数据来源说明。'),
      'R1.3':('收紧有限窗口谱分析表述，历史频谱未重处理',
        '我们已明确谱幅归一化、有限帧窗口以及线性和非线性响应判据，并删除仅凭现有谱图即可证明幅值标度或周期化的表述。当前历史输入、输出帧和FFT保持原样；这项文字说明并不等于完成非整周期泄漏或谐波标度的数据重分析。',
        '第5.2节Fast-Acoustic Receptivity及相应频谱图说明。'),
      'R1.4c':('补明记录窗口，未宣称下游已周期化',
        '修订稿补明E-4记录共45帧，相对时间范围为0至0.0088，最后23帧对应0.0044至0.0088。我们区分相对帧时间、绝对强迫起点与下游周期状态，没有将现有有限记录当作全部下游已经周期化的证据。',
        '第5.2节的输出时间与有限窗口说明。'),
      'R1.6':('统一出口尺度与AD分支，物理影响对照待补',
        '我们已统一共享NS/AD的出口压力尺度与ALE分支，并完成相应短检查。另准备了只恢复旧出口目标项的独立控制版本，原函数及重新生成切线的4配置、240项附加短检查通过。上述结果验证代码一致性，尚不能量化旧目标项对收敛基流或扰动响应的影响。',
        '第3.4节出口条件及算子验证部分；独立出口目标控制副本。'),
      'R1.8':('补充输入接口与构建核查，性能和Linux原生验收待补',
        '我们已补充原生隐式/GMRES短验收，并修复独立输入接口。39项输入短检查覆盖33配置和55个输入或派生量，1/4-rank及父版本所检查值一致。GNU Make 4.4.1干运行能够解析指定基准和规范化依赖规则，未复现所怀疑的孤立续行错误。修订稿明确这些检查不提供墙钟、总MPI内存、每周期成本或目标Linux环境的原生构建证据。',
        '软件实现与构建说明、第3.5节及对应原生短验收记录。'),
      'R1.9b':('补充圆柱热流和三组温度比较，独立定量标量仍待补',
        f'我们已补齐实验原始文献，保留原壁压曲线及相对Zhong数值参考的0.147%结果。图{cyl["number"]}(b)新增Kopriva报告中的归一化热流参考与8个可辨实验点，约0.8%只表示数值热流形状比较，不是实验误差。图{cyl["number"]}(c)采用本文、上半幅Kopriva谱方法及下半幅Zhong五阶结果的三组温度等值线，各源图分别按自身壁面、出口及驻点轴标定。我们补正最低4.25级激波侧描线，检查全部32个参考分支位于圆柱实体之外，并修正5.50级近壁端点外推越界：两幅各自以本源5.75级轮廓及可辨5.50级间距估计遮挡段。下半幅6.00至6.75级部分遮挡段则借用上半幅形状并施加下半幅可辨段测得的位移；这些推断均在正文披露。计算等值线采用保留原101×61节点值的16倍双线性单元细分。正文和图注明确：遮挡段的重建仅作示意，不参与独立定量验证。这些补充未被写成新生产计算，温度剖面或脱体距的独立外部定量标量仍需补充。',
        f'第4.2节；图{cyl["number"]}(b,c)，第{cyl["page"]}页；其后热流与温度比较说明。'),
      'R1.M09':('补充等值线数值及重建说明，原扰动图来源仍待匹配',
        '修订稿的圆柱三组温度等值线统一采用4.25至7.50、间隔0.25的14个级别，图内显示温度范围和标值，正文及图注说明参考来源和重建段的定性用途。钝锥壁压图保留真实数值色标。图6所对应181×161×8原始扰动场及其等值线设置尚未匹配，未用其他网格结果替代。',
        f'图{cyl["number"]}(c)及其图注，第{cyl["page"]}页；图6与钝锥壁压图。')}
    names=dict(complete='已完整完成',partial='部分完成',long_compute_hold='主要待补算')
    records=[]
    for v in progress['entries']:
        ident=v['ID'];assert v['original']==quotes[ident]
        if v['state']=='complete':
            old=existing[ident];title,reply,location=old['title'],old['reply_cn'],old['location']
        else:title,reply,location=extra[ident]
        records.append(dict(ID=ident,state=v['state'],state_cn=names[v['state']],concern_cn=v['concern'],
            original=quotes[ident],title=title,reply_cn=reply,location=location,
            completed=v['completed'],remaining=v['remaining'],evidence=v['evidence'],case_directories=v.get('case_directories',[])))
    assert len(records)==31 and len(existing)==19
    summary='本中文稿逐条对应原审稿报告拆分的31项：19项完整完成、10项部分完成、2项主要待补算。红字仅表示已落实的回复或修改，未完成要求保留黑色。本文仍为返修工作稿，不能据此视为全部审稿要求已完成。旧频率、采样帧和FFT不变，11个补算case均未启动。'
    strategy=dict(mode='revise',decision_type='not supplied; one reviewer report available',language='Chinese',
        readiness='draft_with_placeholders',main_risks=['Actual physical NS/LNS comparisons pending','Grid convergence pending',
        'Independent quantitative temperature/stand-off benchmark not complete','Linux native build and performance pending'],
        comment_order=[v['ID'] for v in records],editor_decision_letter_supplied=False)
    manifest=dict(readiness='draft_with_placeholders',review_counts=progress['counts'],manuscript_pdf='output/pdf/manuscript_v4_approved_figure_revision.pdf',
        manuscript_tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),
        original_quotes_sha256=qhash,figure_locations=labels,records=records,strategy=strategy,production_runs_launched=False)
    (D/'responses_approved_figure_cn.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    for mode in ['all','completed']:
        chosen=records if mode=='all' else [x for x in records if x['state']=='complete']
        title='审稿意见逐条回复（中文修订稿）' if mode=='all' else '已完成审稿意见逐条回复说明（中文）'
        tex=[PREAMBLE,r'\begin{center}\Large\bfseries '+esc(title)+r'\end{center}',esc(summary)+r'\par',
            esc('感谢审稿人的详细意见。以下按原意见逐项说明已落实的修正；尚缺结果的条目单独标明待补内容。')+r'\par']
        md=['# '+title,'',summary,'']
        for v in chosen:
            heading=v['ID']+'：'+v['title']
            tex.extend([r'\Needspace{7\baselineskip}',r'\subsection*{'+esc(heading)+'}',
                r'\textbf{状态：}'+esc(v['state_cn'])+r'\par',r'\textbf{审稿原文：}',
                r'\begin{quote}\small '+esc(' '.join(v['original'].split()))+r'\end{quote}',
                r'\textbf{回复：}\done{'+esc(v['reply_cn'])+r'}\par'])
            md.extend(['## '+heading,'','**状态：** '+v['state_cn'],'','**审稿原文：**','',
                '\n'.join('> '+line for line in v['original'].splitlines()),'','**回复：** '+v['reply_cn'],''])
            if v['remaining']:
                pending='；'.join(v['remaining'])
                tex.extend([r'\textbf{待补齐后完成本条回复：}'+esc(pending)+r'\par'])
                md.extend(['**待补齐后完成本条回复：** '+pending,''])
            tex.extend([r'\textbf{修改位置：}'+esc(v['location'])+r'\par',
                r'{\small 核对证据：\texttt{'+esc(v['evidence']).replace('/',r'/\allowbreak{}').replace(r'\_',r'\_\allowbreak{}')+r'}}\par'])
            md.extend(['**修改位置：** '+v['location'],'','**核对证据：** `'+v['evidence']+'`',''])
        if mode=='completed':
            tex.append(r'\section*{未完成条目概览}')
            md.extend(['# 未完成条目概览',''])
            for v in records:
                if v['state']=='complete':continue
                sentence=v['ID']+'（'+v['state_cn']+'）：'+'；'.join(v['remaining'])
                tex.append(esc(sentence)+r'\par');md.extend([sentence,''])
        tex.append(r'\end{document}')
        texpath=D/('responses_approved_figure_cn.tex' if mode=='all' else 'completed_responses_cn.tex')
        mdpath=D/('审稿意见逐条回复_中文修订稿.md' if mode=='all' else '已完成审稿意见逐条回复_中文.md')
        texpath.write_text('\n'.join(tex),encoding='utf8');mdpath.write_text('\n'.join(md),encoding='utf8')
    completed.update(manuscript_pdf=manifest['manuscript_pdf'],manuscript_tex_sha256=manifest['manuscript_tex_sha256'],
        records=[v for v in records if v['state']=='complete'],readiness='completed_subset_not_full_resubmission',
        full_replies='revision/responses_approved_figure_cn.json')
    (D/'completed_responses_cn.json').write_text(json.dumps(completed,ensure_ascii=False,indent=2),encoding='utf8')
    # Progress files are generated from the already-updated state, never from
    # the older builder's hard-coded action dictionary.
    title='审稿意见完成进度（红字版）'
    tex=[PREAMBLE,r'\begin{center}\Large\bfseries '+title+r'\end{center}',esc(summary)+r'\par',
        r'\begin{longtable}{p{1.2cm}p{10.1cm}p{2.6cm}}编号 & 审稿关注 & 状态 \\\hline']
    h=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>'+title+'</title><style>body{max-width:1080px;margin:30px auto;font:15px/1.75 "Microsoft YaHei",sans-serif}.done{color:#c00000}blockquote{white-space:pre-wrap;background:#f5f5f5;padding:12px}section{border-top:1px solid #bbb;margin-top:22px}code{overflow-wrap:anywhere}</style><h1>'+title+'</h1><p>'+html.escape(summary)+'</p>']
    task=['# 审稿意见逐条执行对照','',summary,'']
    for v in records:
        text=esc(v['ID'])+' & '+esc(v['concern_cn'])+' & '+esc(v['state_cn'])+r'\\'
        if v['state']=='complete':text=r'\done{'+esc(v['ID'])+'} & '+r'\done{'+esc(v['concern_cn'])+'} & '+r'\done{'+esc(v['state_cn'])+r'}\\'
        tex.append(text)
    tex.extend([r'\end{longtable}',r'\clearpage'])
    for v in records:
        tex.extend([r'\Needspace{7\baselineskip}',r'\subsection*{'+esc(v['ID']+'：'+v['concern_cn'])+'}',esc(v['state_cn'])+r'\par'])
        original=esc(' '.join(v['original'].split()))
        if v['state']=='complete':original=r'\done{'+original+'}'
        tex.append(r'\begin{quote}\small '+original+r'\end{quote}')
        h.append('<section id="'+v['ID']+'"><h2>'+html.escape(v['ID']+'：'+v['concern_cn'])+'</h2><p>'+v['state_cn']+'</p><blockquote'+(' class="done"' if v['state']=='complete' else '')+'>'+html.escape(v['original'])+'</blockquote>')
        task.extend(['## '+v['ID']+'：'+v['concern_cn'],'','状态：'+v['state_cn'],''])
        for s in v['completed']:
            tex.append(r'\done{已完成：'+esc(s)+r'}\par');h.append('<p class="done">已完成：'+html.escape(s)+'</p>');task.extend(['已完成：'+s,''])
        for s in v['remaining']:
            tex.append('未完成：'+esc(s)+r'\par');h.append('<p>未完成：'+html.escape(s)+'</p>');task.extend(['未完成：'+s,''])
        evidence=esc(v['evidence']).replace('/',r'/\allowbreak{}').replace(r'\_',r'\_\allowbreak{}')
        tex.append(r'{\small 证据：\texttt{'+evidence+r'}}\par')
        h.append('<p>证据：<code>'+html.escape(v['evidence'])+'</code></p></section>')
    tex.append(r'\end{document}');h.append('</html>')
    (D/'reviewer_progress.tex').write_text('\n'.join(tex),encoding='utf8')
    (D/'审稿意见完成进度_红字版.html').write_text('\n'.join(h),encoding='utf8')
    (D/'审稿意见逐条对照.md').write_text('\n'.join(task),encoding='utf8')
    (D/'response_strategy_approved_figure_cn.json').write_text(json.dumps(strategy,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(replies=len(records),counts=progress['counts'],cylinder_figure=cyl,original_quotes_preserved=True),ensure_ascii=False))

if __name__=='__main__':main()
