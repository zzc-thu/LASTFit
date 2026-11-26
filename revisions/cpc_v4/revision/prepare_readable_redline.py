"""Keep the manuscript readable; full red deletions remain in the comparison."""
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parents[1]
p=root/'cpc_new_CPCstyle_CPC_v4.tex';text=p.read_text(encoding='utf-8')
old=r'\DeclareRobustCommand{\revdel}[1]{{\color{red}\hypersetup{linkcolor=red,citecolor=red,urlcolor=red}\sout{#1}}}'
assert text.count(old)==1
text=text.replace(old,r'\DeclareRobustCommand{\revdel}[1]{} % Deleted text is retained in source and shown red-struck in the comparison HTML.')
text=text.replace(r'\usepackage[normalem]{ulem}'+'\n','')
text=text.replace(r'\rev{-}\rev{-}',r'\rev{--}')
text=text.replace('lexical additions/replacements red; deleted prose red with strikeout; unchanged prose retains its color.','lexical additions/replacements red; unchanged prose retains its color. Deletions are shown red-struck in the full comparison, not duplicated in this readable manuscript.')
p.write_text(text,encoding='utf-8',newline='\n')
sha=hashlib.sha256(p.read_bytes()).hexdigest()
q=root/'revision/text_revision_manifest.json';m=json.loads(q.read_text(encoding='utf-8'));m.update(revised_tex_sha256=sha,redline_style='Readable manuscript: only inserted/replaced wording red. Original retained wording black. Deleted wording retained in revdel source arguments and displayed red-struck in full HTML comparison.');q.write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf-8')
for q in [root/'README.md',root/'revision/本轮文本修改说明.md']:
    s=q.read_text(encoding='utf-8')
    s=s.replace('普通文字删减显示红色删除线','删减原文在配套逐字对照中显示红色删除线')
    s=s.replace('普通文字删减以红色删除线显示','普通文字删减在配套对照中以红色删除线显示')
    s=s.replace('删除的普通文字显示红色删除线','删除的普通文字在对照文件中显示红色删除线')
    s=s.replace('普通删减文字在正文显示红色删除线','普通删减文字在配套对照中显示红色删除线')
    q.write_text(s,encoding='utf-8')
(root/'revision/readable_redline_policy.json').write_text(json.dumps(dict(tex_sha256=sha,manuscript_additions_and_replacements='red',retained_original='black',deletions='Red strikeout in revision/逐字修订对照.html; original deleted source also retained in revdel arguments.',reason='Avoid duplicating replaced prose and long obsolete equations inside the readable manuscript.'),ensure_ascii=False,indent=2),encoding='utf-8')
print(sha)
