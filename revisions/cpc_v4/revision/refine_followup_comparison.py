from pathlib import Path
import re,json,html,difflib
root=Path(__file__).resolve().parents[1]
def strip_markup(s):
    out=[];i=0
    while i<len(s):
        command=next((x for x in [r'\revdel{',r'\rev{'] if s.startswith(x,i)),None)
        if command:
            start=i+len(command);j=start;level=1
            while level:
                if s[j]=='{' and s[j-1]!='\\':level+=1
                elif s[j]=='}' and s[j-1]!='\\':level-=1
                j+=1
            if command==r'\rev{':out.append(strip_markup(s[start:j-1]))
            i=j
        else:out.append(s[i]);i+=1
    return ''.join(out)
def tokens(s):return re.findall(r"\$[^$]*\$|\\[A-Za-z]+|[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*|\s+|.",s,re.S)
p=root/'revision/逐字修订对照.html';page=p.read_text(encoding='utf-8')
page=re.sub(r'<section><h2>A\d+\b.*?(?=</html>)','',page,flags=re.S)
sections=[]
for index,e in enumerate(json.loads((root/'revision/audited_text_changes.json').read_text(encoding='utf-8')),1):
    old,new=tokens(strip_markup(e['old'])),tokens(strip_markup(e['new']))
    left=[];right=[]
    for tag,a,b,c,d in difflib.SequenceMatcher(None,old,new,autojunk=False).get_opcodes():
        aa,bb=html.escape(''.join(old[a:b])),html.escape(''.join(new[c:d]))
        left.append(aa if tag=='equal' else '<del>'+aa+'</del>')
        right.append(bb if tag=='equal' else '<ins>'+bb+'</ins>')
    sections.append('<section><h2>A'+str(index)+' '+html.escape(e['reason'])+'</h2><div class="cols"><pre>'+''.join(left)+'</pre><pre>'+''.join(right)+'</pre></div></section>')
page=page.replace('</html>',''.join(sections)+'</html>');p.write_text(page,encoding='utf-8')
print('Refined follow-up comparisons:',len(sections))
