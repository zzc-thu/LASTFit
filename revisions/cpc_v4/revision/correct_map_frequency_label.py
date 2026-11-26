from pathlib import Path
import json,hashlib,html
root=Path(__file__).resolve().parents[1]
p=root/'cpc_new_CPCstyle_CPC_v4.tex';text=p.read_text(encoding='utf-8')
old=r'For the harmonic maps, $\hat p_1$ denotes the first-harmonic coefficient at $f_0$.'
new=r'For the harmonic maps, $\hat p_1$ denotes the \revdel{first-harmonic coefficient at $f_0$}\rev{complex peak amplitude at the archived analysis frequency $f_{\rm a}=666.66667$, rather than the prescribed $f_0=687.01884$}.'
assert text.count(old)==1
text=text.replace(old,new,1);p.write_text(text,encoding='utf-8',newline='\n')
q=root/'revision/audited_text_changes.json';edits=json.loads(q.read_text(encoding='utf-8'));edits.append(dict(old=old,new=new,reason='明确旧图13谐波地图实际是在fa=666.67提取，不能把旧场当作真实f0=687.02的结果；同时区分峰值振幅与系数。'));q.write_text(json.dumps(edits,ensure_ascii=False,indent=2),encoding='utf-8')
sha=hashlib.sha256(p.read_bytes()).hexdigest()
for name in ['text_revision_manifest.json','readable_redline_policy.json']:
    q=root/'revision'/name;obj=json.loads(q.read_text(encoding='utf-8'))
    if name=='text_revision_manifest.json':obj.update(revised_tex_sha256=sha,additional_audited_edits=len(edits))
    else:obj['tex_sha256']=sha
    q.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
q=root/'revision/逐字修订对照.html';page=q.read_text(encoding='utf-8');page=page.replace('</html>','<section><h2>A9 旧谐波地图频率与峰值振幅定义</h2><div class="cols"><pre><del>'+html.escape(old)+'</del></pre><pre>'+html.escape(new)+'</pre></div></section></html>');q.write_text(page,encoding='utf-8')
for name in ['本轮文本修改说明.md']:
    q=root/'revision'/name;value=q.read_text(encoding='utf-8').replace('已增加8处','已增加9处');q.write_text(value,encoding='utf-8')
print(sha)
