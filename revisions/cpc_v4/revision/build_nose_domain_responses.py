"""Synchronise all 31 preserved review comments with the approved nose-domain edit."""
from pathlib import Path
import json,re,hashlib,html,sys,csv
R=Path(__file__).resolve().parents[1];D=R/'revision';sys.path.insert(0,str(D))
from build_approved_figure_responses import PREAMBLE,esc

def main():
 progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf8'))
 old=json.loads((D/'history/pre_nose_domain_paper_20261126/revision/responses_approved_figure_cn.json').read_text(encoding='utf8'))
 entries={v['ID']:v for v in progress['entries']};quotes={v['ID']:v['original'] for v in old['records']}
 qsha=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
 assert qsha=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
 aux=(R/'tmp/nose_domain_revision_20261126/manuscript_v4_nose_domain_revision/manuscript_v4_nose_domain_revision.aux').read_text(encoding='utf8',errors='replace')
 labels={k:dict(number=n,page=p) for k,n,p in re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{([^}]+)\}',aux)}
 f=labels['fig:cone_pressure_compare'];tb=labels['tab:cone_pressure_error'];grid=labels['fig:cone_mesh'];cyl=labels['fig:cylinder_compare']
 changed={
 'R1.2b':('已找回30×101×40圆头场并说明与仓库示例的区别',
  '我们重新定位了原30×101×40网格的圆头段场文件。保存范围为31×101×41，扣除一行极轴ghost和一层周向周期重复后，物理网格与原稿记录一致。图9现在仅采用这份场；其壁面为单位球形圆头，终点对应5°球锥连接位置，实际范围为0.02514≤s/r_n≤1.48353，没有保存直锥段。120×151×40仓库示例是另一份数据，正文和复现记录已分开说明。我们没有将30点圆头段说成已完成空间收敛验证，准确原生产配置与完整收敛历史仍列为待核实。',
  f'第4.4节；图{grid["number"]}及图{f["number"]}（第{f["page"]}页）；第6节数据来源说明。'),
 'R1.9a':('已改用真实圆头域并补入迎风减背风压差比较',
  '我们已按建议同时展示两面壁压和迎风减背风压差。图9改用找回的30×101×40圆头场，曲线只画至实际终点s/r_n=1.48353，没有补画下游，也没有平移、滤波或调幅以贴合文献。Li等原图3的左右实线分别对应背风面和迎风面，按各自刻度独立标定，先重建两条压力线再相减。表中改用双方共有的0.05≤s/r_n≤1.45区间及61个等距评价站位；两面范围归一化RMS差异约0.158%和0.145%。压差RMS差异为0.01498，最大绝对差异为0.03247，采样峰值约1.543，文献重建峰值约1.553。旧全长比较的0.481%/0.552%及2.6%数字已从本节撤换。正文明确这些是有限圆头域内相对数值读图曲线的差异，不是实验误差、全长验证或修复后求解器的生产验收。原生产配置和完整收敛历史尚待核实，因此本条的完整验收状态仍保留为部分完成。',
  f'第4.4节比较说明；图{f["number"]}(a–c)，第{f["page"]}页；表{tb["number"]}，第{tb["page"]}页；第6节数据来源。'),
 'R1.M09':('保留图8完整数值色标，未匹配扰动图仍明确待核实',
  '图8已按作者要求恢复原网格和原云图，保留原U、P标记及两组完整数值色标，图注说明其定性展示用途。图4(c)保留4.25至7.50、间隔0.25的14级温度等值线及来源/重建说明。图6对应的181×161×8原始扰动场和等值线设置仍未匹配，未用其他网格结果替代。',
  f'图{grid["number"]}(b)及图注，第{grid["page"]}页；图{cyl["number"]}(c)及图注，第{cyl["page"]}页；图6相关来源说明。')}
 records=[];names=dict(complete='已完整完成',partial='部分完成',long_compute_hold='主要待补算')
 for item in old['records']:
  v=dict(item);p=entries[v['ID']];assert p['original']==v['original']
  for key in ['state','completed','remaining','evidence','case_directories']:
   if key in p:v[key]=p[key]
  v['state_cn']=names[v['state']]
  if v['ID'] in changed:v['title'],v['reply_cn'],v['location']=changed[v['ID']]
  if v['ID']=='R1.9b':v['location']=f'第4.2节；图{cyl["number"]}(b,c)，第{cyl["page"]}页；热流与温度比较段落。'
  records.append(v)
 counts={k:sum(v['state']==k for v in records) for k in ['complete','partial','long_compute_hold']}
 assert counts==dict(complete=18,partial=11,long_compute_hold=2)
 summary='本中文修订稿逐条对应31项审稿意见：18项完整完成、11项部分完成、2项主要待补算。红字表示已落实的回复或修订内容；未完成要求单独保留黑色。图9只比较找回圆头场的实际范围，原配置及完整收敛来源仍待核实，不能将本稿视为全部审稿要求已经完成。历史频率、采样帧和FFT不变，11个待长算case均未启动。'
 manifest=dict(readiness='draft_with_placeholders',review_counts=counts,manuscript_pdf='output/pdf/manuscript_v4_nose_domain_revision.pdf',manuscript_tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),original_quotes_sha256=qsha,records=records,figure_locations=labels,production_runs_launched=False)
 (D/'responses_nose_domain_cn.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
 for mode in ['all','completed']:
  rows=records if mode=='all' else [v for v in records if v['state']=='complete']
  title='审稿意见逐条回复（中文修订稿）' if mode=='all' else '已完成审稿意见逐条回复说明（中文）'
  tex=[PREAMBLE,r'\begin{center}\Large\bfseries '+title+r'\end{center}',esc(summary)+r'\par'];md=['# '+title,'',summary,'']
  for v in rows:
   heading=v['ID']+'：'+v['title'];tex += [r'\Needspace{7\baselineskip}',r'\subsection*{'+esc(heading)+'}',r'\textbf{状态：}'+v['state_cn']+r'\par',r'\textbf{审稿原文：}',r'\begin{quote}\small '+esc(' '.join(v['original'].split()))+r'\end{quote}',r'\textbf{回复：}\done{'+esc(v['reply_cn'])+r'}\par']
   md += ['## '+heading,'','**状态：** '+v['state_cn'],'','**审稿原文：**','','\n'.join('> '+x for x in v['original'].splitlines()),'','**回复：** '+v['reply_cn'],'']
   if v['remaining']:
    pending='；'.join(v['remaining']);tex.append(r'\textbf{待补内容：}'+esc(pending)+r'\par');md += ['**待补内容：** '+pending,'']
   tex += [r'\textbf{修改位置：}'+esc(v['location'])+r'\par',r'{\small 核对证据：\texttt{'+esc(v['evidence']).replace('/',r'/\allowbreak{}').replace(r'\_',r'\_\allowbreak{}')+r'}}\par']
   md += ['**修改位置：** '+v['location'],'','**核对证据：** `'+v['evidence']+'`','']
  if mode=='completed':
   tex.append(r'\section*{未完成条目概览}');md += ['# 未完成条目概览','']
   for v in records:
    if v['state']=='complete':continue
    s=v['ID']+'（'+v['state_cn']+'）：'+'；'.join(v['remaining']);tex.append(esc(s)+r'\par');md += [s,'']
  tex.append(r'\end{document}');job='responses_nose_domain_cn' if mode=='all' else 'completed_responses_cn'
  (D/(job+'.tex')).write_text('\n'.join(tex),encoding='utf8')
  (D/('审稿意见逐条回复_中文修订稿.md' if mode=='all' else '已完成审稿意见逐条回复_中文.md')).write_text('\n'.join(md),encoding='utf8')
 (D/'completed_responses_cn.json').write_text(json.dumps(dict(manifest,records=[v for v in records if v['state']=='complete'],readiness='completed_subset_not_full_resubmission'),ensure_ascii=False,indent=2),encoding='utf8')
 title='审稿意见完成进度（红字版）';tex=[PREAMBLE,r'\begin{center}\Large\bfseries '+title+r'\end{center}',esc(summary)+r'\par',r'\begin{longtable}{p{1.2cm}p{10.1cm}p{2.6cm}}编号 & 审稿关注 & 状态 \\\hline']
 h=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><style>body{max-width:1080px;margin:30px auto;font:15px/1.75 "Microsoft YaHei",sans-serif}.done{color:#c00000}blockquote{white-space:pre-wrap;background:#f5f5f5;padding:12px}section{border-top:1px solid #bbb;margin-top:22px}code{overflow-wrap:anywhere}</style><h1>'+title+'</h1><p>'+html.escape(summary)+'</p>'];task=['# 审稿意见逐条执行对照','',summary,'']
 for v in records:
  vals=[esc(v['ID']),esc(v['concern_cn']),esc(v['state_cn'])]
  if v['state']=='complete':vals=[r'\done{'+x+'}' for x in vals]
  tex.append(' & '.join(vals)+r'\\')
 tex += [r'\end{longtable}',r'\clearpage']
 for v in records:
  heading=v['ID']+'：'+v['concern_cn'];tex += [r'\Needspace{7\baselineskip}',r'\subsection*{'+esc(heading)+'}',v['state_cn']+r'\par']
  quote=esc(' '.join(v['original'].split()))
  if v['state']=='complete':quote=r'\done{'+quote+'}'
  tex.append(r'\begin{quote}\small '+quote+r'\end{quote}');h.append('<section><h2>'+html.escape(heading)+'</h2><p>'+v['state_cn']+'</p><blockquote'+(' class="done"' if v['state']=='complete' else '')+'>'+html.escape(v['original'])+'</blockquote>');task += ['## '+heading,'','状态：'+v['state_cn'],'']
  for label,key in [('已完成','completed'),('未完成','remaining')]:
   for s in v[key]:
    text=esc(label+'：'+s);tex.append((r'\done{'+text+'}' if key=='completed' else text)+r'\par');h.append('<p'+(' class="done"' if key=='completed' else '')+'>'+html.escape(label+'：'+s)+'</p>');task += [label+'：'+s,'']
  tex.append(r'{\small 证据：\texttt{'+esc(v['evidence']).replace('/',r'/\allowbreak{}').replace(r'\_',r'\_\allowbreak{}')+r'}}\par');h.append('<p>证据：<code>'+html.escape(v['evidence'])+'</code></p></section>')
 tex.append(r'\end{document}');h.append('</html>')
 (D/'reviewer_progress.tex').write_text('\n'.join(tex),encoding='utf8');(D/'审稿意见完成进度_红字版.html').write_text('\n'.join(h),encoding='utf8');(D/'审稿意见逐条对照.md').write_text('\n'.join(task),encoding='utf8')
 # Keep the spreadsheet-style task list consistent where corresponding columns exist.
 path=D/'审稿意见逐条任务表.csv'
 with path.open(encoding='utf-8-sig',newline='') as f:reader=csv.DictReader(f);fieldnames=reader.fieldnames;rows=list(reader)
 for row in rows:
  ident=next((value for value in row.values() if value in entries),None)
  if not ident:continue
  v=entries[ident]
  for key in row:
   if key in ['状态','执行状态','完成状态']:row[key]=names[v['state']]
   elif key in ['已完成','已完成内容']:row[key]='；'.join(v['completed'])
   elif key in ['待完成','剩余工作','未完成']:row[key]='；'.join(v['remaining'])
   elif key in ['证据','核对证据']:row[key]=v['evidence']
 with path.open('w',encoding='utf8',newline='') as f:writer=csv.DictWriter(f,fieldnames=fieldnames);writer.writeheader();writer.writerows(rows)
 print(json.dumps(dict(comments=len(records),counts=counts,figure9=labels['fig:cone_pressure_compare'],table=tb,original_quote_hash=qsha),ensure_ascii=False))
if __name__=='__main__':main()
