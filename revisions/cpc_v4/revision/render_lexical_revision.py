"""Shared lexical renderer: unchanged v3 words black, additions red."""
import difflib,html,re
def units(s):
    out=[];i=0
    while i<len(s):
        m=re.match(r'\\begin\{(equation\*?|table\*?|figure\*?)\}',s[i:])
        if m:
            end='\\end{'+m[1]+'}';j=s.index(end,i)+len(end);out.append(s[i:j]);i=j;continue
        if s[i]=='$':
            j=i+1
            while j<len(s) and (s[j]!='$' or s[j-1]=='\\'):j+=1
            assert j<len(s);out.append(s[i:j+1]);i=j+1;continue
        if s[i]=='\\':
            m=re.match(r'\\(?:[A-Za-z]+\*?|.)',s[i:]);j=i+len(m[0])
            if j<len(s) and s[j]=='[':j=s.index(']',j)+1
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
def red(token):
    if not token.strip():return token
    if token.startswith(r'\begin{equation'):return '\\begin{revision}\n'+token+'\n\\end{revision}'
    if token.startswith((r'\begin{table',r'\begin{figure')):
        i=token.index('\n');j=token.rfind(r'\end{')
        return token[:i]+'\n\\begin{revision}\n'+token[i+1:j]+'\\par\n\\end{revision}\n'+token[j:]
    if re.match(r'\\(?:begin|end|label|bibitem|appendix|item|centering|FloatBarrier|vspace|setlength|renewcommand)\b',token):return token
    m=re.fullmatch(r'(\\(?:sub)*section\*?)(\[[^]]*\])?\{(.*)\}',token,re.S)
    if m:return m[1]+(m[2] or '')+'{\\rev{'+m[3]+'}}'
    return r'\rev{'+token+'}'
def blocks(s):
    result=[];pos=0
    for m in re.finditer(r'\\begin\{(equation\*?|table\*?|figure\*?)\}.*?\\end\{\1\}',s,re.S):
        result.extend(s[pos:m.start()].splitlines(keepends=True));result.append(m[0]);pos=m.end()
    return result+s[pos:].splitlines(keepends=True)
def render(baseline,new):
    bb=baseline.split(r'\begin{document}',1)[1];preamble,nb=new.split(r'\begin{document}',1)
    chunks=[];old_html=[];new_html=[];counts=dict(kept=0,inserted=0,deleted=0)
    def diff(old,new):
        a,b=units(old),units(new)
        for tag,i,j,k,l in difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
            gone=''.join(a[i:j]);added=''.join(b[k:l])
            if tag=='equal':
                chunks.append(added);old_html.append(html.escape(gone));new_html.append(html.escape(added));counts['kept']+=j-i
            else:
                if tag in ('delete','replace'):old_html.append('<del>'+html.escape(gone)+'</del>');counts['deleted']+=j-i
                if tag in ('insert','replace'):chunks.extend(red(t) for t in b[k:l]);new_html.append('<ins>'+html.escape(added)+'</ins>');counts['inserted']+=l-k
    a,b=blocks(bb),blocks(nb)
    for tag,i,j,k,l in difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
        old=''.join(a[i:j]);new=''.join(b[k:l])
        if tag=='equal':chunks.append(new);old_html.append(html.escape(old));new_html.append(html.escape(new));counts['kept']+=len(units(new))
        else:diff(old,new)
    marked=preamble+r'\begin{document}'+''.join(chunks)
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>CPC v4逐词修订</title><style>body{font:15px/1.5 Microsoft YaHei,sans-serif;margin:24px}.cols{display:grid;grid-template-columns:1fr 1fr;gap:20px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:13px/1.5 Consolas,monospace;background:#f7f7f7;padding:12px}del{color:#d00000;text-decoration:line-through}ins{color:#d00000;text-decoration:none}</style><h1>相对v3的完整逐词修订对照</h1><p>左：v3，红色删除线为删减或替换；右：当前v4，仅新增／替换为红色。完整新公式及新表格按LaTeX单元标记。原始图片文件保留；新增和重绘图见当前稿。历史频率与采样保持不变。</p><div class="cols"><pre>'''+''.join(old_html)+'</pre><pre>'+''.join(new_html)+'</pre></div></html>'
    return marked,page,counts
