"""Refine the first-round block markup into lexical red changes against v3."""
from pathlib import Path
import re, json, difflib, hashlib, html

root=Path(__file__).resolve().parents[1]
target=root/'cpc_new_CPCstyle_CPC_v4.tex'
history=root/'revision/history';history.mkdir(exist_ok=True)
before=history/'round1_block_red.tex'
if not before.exists():before.write_bytes(target.read_bytes())
text=before.read_text(encoding='utf-8')
pending_comments=re.findall(r'^% REVISION_PENDING[^\n]*\n',text,re.M)
text=re.sub(r'^% REVISION_PENDING[^\n]*\n','',text,flags=re.M)
changes=json.loads((root/'revision/text_changes.json').read_text(encoding='utf-8'))

def units(s):
    """Never split inline/display math, environments, or commands with arguments."""
    out=[];i=0
    while i<len(s):
        if s.startswith(r'\begin{equation}',i) or s.startswith(r'\begin{equation*}',i):
            env='equation*' if s.startswith(r'\begin{equation*}',i) else 'equation'
            j=s.index('\\end{'+env+'}',i)+len('\\end{'+env+'}')
            out.append(s[i:j]);i=j;continue
        if s[i]=='$':
            j=i+1
            while j<len(s) and (s[j]!='$' or s[j-1]=='\\'):j+=1
            if j==len(s):raise ValueError('Unclosed math '+s[i:i+100])
            out.append(s[i:j+1]);i=j+1;continue
        if s[i]=='\\':
            m=re.match(r'\\(?:[A-Za-z]+\*?|.)',s[i:]);j=i+len(m[0])
            if j<len(s) and s[j]=='[':
                j=s.index(']',j)+1
            while j<len(s) and s[j]=='{':
                n=1;j+=1
                while n:
                    if s[j]=='{' and s[j-1]!='\\':n+=1
                    elif s[j]=='}' and s[j-1]!='\\':n-=1
                    j+=1
            out.append(s[i:j]);i=j;continue
        m=re.match(r'[A-Za-z0-9]+(?:[-\x27][A-Za-z0-9]+)*|\s+|.',s[i:],re.S)
        out.append(m[0]);i+=len(m[0])
    return out

def red(s):
    if not s.strip():return s
    if r'\begin{equation' in s:
        # Color outside display environments, never splice color groups into align rows.
        return '\\begin{revision}\n'+s+'\n\\end{revision}'
    if s.startswith((r'\section{',r'\subsection{')):
        m=re.fullmatch(r'(\\(?:sub)?section)\{(.*)\}',s,re.S)
        if m:return m[1]+'{\\rev{'+m[2]+'}}'
    return r'\rev{'+s+'}'

def deleted(s):
    if not s.strip():return ''
    # Whole equations, labels and structural commands are preserved in the full
    # comparison file rather than struck across pages inside the manuscript.
    if any(x in s for x in [r'\begin',r'\end',r'\section',r'\subsection',r'\label',r'\begingroup',r'\endgroup',r'\setlength']):return ''
    if s.count('$')%2:return ''
    # Atomic inline math is boxed to keep ulem out of math mode.
    s=re.sub(r'\$([^$]*)\$',lambda m:r'\mbox{$'+m[1]+'$}',s)
    s=re.sub(r'\\(?:cite[pt]?|eqref|ref|url)\{[^}]*\}',lambda m:r'\mbox{'+m[0]+'}',s)
    s=re.sub(r'\s+',' ',s)
    return r'\revdel{'+s+'}'

counts=dict(kept_tokens=0,inserted_tokens=0,deleted_tokens=0,refined_groups=0)
comparisons=[]
for c in changes:
    old,new=c['old'],c['new']
    block='\\begin{revision}\n'+new+'\n\\end{revision}'
    inline=r'\rev{'+new+'}'
    isblock=block in text
    # Small symbolic replacements already mark just the actual change.
    prose=bool(re.search(r'\b[A-Za-z]{3,}\s+[A-Za-z]{3,}\b',new))
    process=bool(old) and (isblock or (inline in text and len(old)>35 and len(new)>35 and not new.startswith('\\') and prose))
    a,b=units(old),units(new)
    fragments=[];oldhtml=[];newhtml=[]
    for tag,i,j,k,l in difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
        gone,added=''.join(a[i:j]),''.join(b[k:l])
        if tag=='equal':
            fragments.append(added);oldhtml.append(html.escape(gone));newhtml.append(html.escape(added));counts['kept_tokens']+=l-k
        else:
            if tag in ('delete','replace'):
                fragments.append(deleted(gone));oldhtml.append('<del>'+html.escape(gone)+'</del>');counts['deleted_tokens']+=j-i
            if tag in ('insert','replace'):
                # Keep environment boundaries out of inline color groups.
                for token in b[k:l]:fragments.append(red(token))
                newhtml.append('<ins>'+html.escape(added)+'</ins>');counts['inserted_tokens']+=l-k
    if process:
        result=''.join(fragments)
        text=text.replace(block if isblock else inline,result,1)
        counts['refined_groups']+=1
    comparisons.append('<section><h2>'+html.escape(c['id']+' '+c['reason'])+'</h2><div class="cols"><pre>'+''.join(oldhtml)+'</pre><pre>'+''.join(newhtml)+'</pre></div></section>')

# Consolidate adjacent changes where safe: spacing remains outside math groups.
# Keep tokens separate to allow ulem to break ordinary words across lines.
text=text.replace(r'\usepackage{xcolor}',r'\usepackage{xcolor}'+'\n'+r'\usepackage[normalem]{ulem}')
needle=r'\DeclareRobustCommand{\rev}[1]{{\color{red}\hypersetup{linkcolor=red,citecolor=red,urlcolor=red}#1}}'
text=text.replace(needle,needle+'\n'+r'\DeclareRobustCommand{\revdel}[1]{{\color{red}\hypersetup{linkcolor=red,citecolor=red,urlcolor=red}\sout{#1}}}')
text=text.replace('% Revision convention requested by the author: all additions/replacements vs v3 are red.','% Revision convention requested by the author: lexical additions/replacements red; deleted prose red with strikeout; unchanged prose retains its color.')
text=text.replace(r'\begin{document}',''.join(pending_comments)+'\n'+r'\begin{document}',1)
target.write_text(text,encoding='utf-8',newline='\n')
page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>逐字修订对照</title><style>body{font:16px/1.6 "Microsoft YaHei",sans-serif;margin:2em;max-width:1600px}h2{font-size:18px}.cols{display:grid;grid-template-columns:1fr 1fr;gap:20px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:14px/1.65 Consolas,monospace;background:#f7f7f7;padding:14px}del{color:#d00000;text-decoration:line-through}ins{color:#d00000;text-decoration:none}section{break-inside:avoid;border-top:1px solid #bbb;margin-top:24px}</style><h1>相对v3的逐字修订对照</h1><p>左：原文，删减/替换内容为红色删除线。右：修订稿，仅新增/替换内容为红色，保留原文为黑色。数学公式按完整LaTeX单元比对；整段新增的内容全部为新增，因此标红。主稿中的旧整块公式不再插入，完整删除记录在此保留。此文件是修改对照，不是数值验证。</p>'''+''.join(comparisons)+'</html>'
(root/'revision/逐字修订对照.html').write_text(page,encoding='utf-8')
counts['tex_sha256']=hashlib.sha256(target.read_bytes()).hexdigest()
(root/'revision/word_redline_manifest.json').write_text(json.dumps(counts,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(counts,ensure_ascii=False))
