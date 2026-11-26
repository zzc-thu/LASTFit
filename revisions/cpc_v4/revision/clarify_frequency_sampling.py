"""Document finite-window frequency resolution without changing data or analysis."""
from pathlib import Path
import json, hashlib
root=Path(__file__).resolve().parents[1]
p=root/'cpc_new_CPCstyle_CPC_v4.tex'
s=p.read_text(encoding='utf-8')
old=r'\rev{For the prescribed $M_\infty=6$ and $k_\infty=3700$, the phase relation gives $c_\infty=7/6$, $\omega=4316.6667$, and $f_0=687.01884$ in solver time. The archived post-processing instead evaluates the wall maps at $666.66667$, selected from the finite-window spectrum; this is an analysis-frequency choice, not a conversion of the solver time unit.}'
new=r'\rev{For the prescribed $M_\infty=6$ and $k_\infty=3700$, the phase relation gives $c_\infty=7/6$, $\omega=4316.6667$, and $f_0=687.01884$ in solver time. For $N$ uniformly sampled frames separated by $\Delta t_s$, the FFT frequency spacing is $\Delta f=1/(N\Delta t_s)$. The archived wall maps use the discrete spectral peak at $f_{\rm a}=666.66667$. Its offset from $f_0$ reflects the finite frequency resolution set by the number of sampled frames and their sampling interval.}'
assert s.count(old)==1
s=s.replace(old,new)
s=s.replace('Legacy exporter uses 666.66666667 without time-unit conversion.', 'Legacy exporter uses the finite-window FFT peak 666.66666667; bin spacing is 1/(N*dt_s). Existing data, figures and post-processing are frozen per author instruction on 2026-11-25.')
p.write_text(s,encoding='utf-8',newline='\n')
q=root/'revision/audited_text_changes.json'
edits=json.loads(q.read_text(encoding='utf-8'))
edits.append(dict(old=old,new=new,reason='按作者要求仅补充采样帧数及间隔决定FFT频率分辨率的解释；保留现有图、数据、频率取值与后处理。'))
q.write_text(json.dumps(edits,ensure_ascii=False,indent=2),encoding='utf-8')
sha=hashlib.sha256(p.read_bytes()).hexdigest()
for name in ['text_revision_manifest.json','readable_redline_policy.json']:
    q=root/'revision'/name
    data=json.loads(q.read_text(encoding='utf-8'))
    if name.startswith('text_'): data.update(revised_tex_sha256=sha,additional_audited_edits=len(edits))
    else:data['tex_sha256']=sha
    q.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
(root/'revision/frequency_sampling_policy.json').write_text(json.dumps(dict(
    author_instruction='2026-11-25: frequency issue recorded; do not change processing or results. Explain sampling frame count and interval in manuscript only.',
    f0=687.0188376800149,archived_fa=666.666666666667,
    formula='Delta_f=1/(N*Delta_t_s)',
    changed='Manuscript explanation only; added/replaced prose remains red.',
    not_changed=['post-processing scripts','sampling/output settings','numerical data','scientific figures'],
    tex_sha256=sha),ensure_ascii=False,indent=2),encoding='utf-8')
q=root/'revision/出口极轴及生产输入量纲核查.md'
s=q.read_text(encoding='utf-8')
anchor='### 真实强迫频率与旧谱峰\n'
assert s.count(anchor)==1
s=s.replace(anchor,anchor+'\n**作者后续安排（2026-11-25）**：此项先记录，当前不修改后处理、已有数据、采样设置或科学图片。正文仅说明FFT频率间距由采样帧数及间隔决定，Δf=1/(NΔt_s)，并区分输入频率与谱峰格点。下文重新提取的建议保留为后续事项，不视为当前已授权执行。\n')
q.write_text(s,encoding='utf-8')
print(sha)
