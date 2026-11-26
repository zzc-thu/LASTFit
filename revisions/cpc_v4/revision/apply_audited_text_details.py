"""Small, individually marked corrections supported by the locked-source audit."""
from pathlib import Path
import json,re,hashlib,html
root=Path(__file__).resolve().parents[1]
path=root/'cpc_new_CPCstyle_CPC_v4.tex'
text=path.read_text(encoding='utf-8')
edits=[]
def swap(old,new,note):
    global text
    assert text.count(old)==1,(old[:90],text.count(old))
    text=text.replace(old,new,1);edits.append(dict(old=old,new=new,reason=note))

swap('the unit Reynolds number is $Re_\\infty=6026.6$',r'the \revdel{unit}\rev{reference} Reynolds number is $Re_\infty=6026.6$\rev{, based on $L_{\rm ref}=0.1~{\rm m}$ and corresponding to a unit Reynolds number of $6.0266\times10^4~{\rm m}^{-1}$}', '基准Re_Ref进入黏性算子；将参考Re与有量纲单位Re明确区分。')
swap('a dimensional surface distance is recovered as $s^*=L_{\\rm ref}s$ when the reference length is specified.',r'a dimensional surface distance is recovered as $s^*=L_{\rm ref}s$\revdel{ when the reference length is specified}\rev{. For this HIFiRE geometry, $L_{\rm ref}=1~{\rm m}$, so that the input nose radius $R_{\rm head}=0.00095$ represents $0.95~{\rm mm}$; $\Rey=10.2\times10^6$ then corresponds to a unit Reynolds number of $10.2\times10^6~{\rm m}^{-1}$}.','明确HIFiRE输入坐标与物理鼻半径一致的1m尺度，保留其他原文黑色。')

# Separate coefficient C_n from the complex peak amplitude used by the archived exporter.
swap(r'  \hat{q}_1(x,y)=\frac{1}{N_fT_f}',r'  \rev{C_1}(x,y)=\frac{1}{N_fT_f}', '区分数学傅里叶系数与峰值复振幅。')
swap(r"q'(x,y,t)\exp({\rm i}\omega t)\,{\rm d}t",r"q'(x,y,t)\exp(\rev{-}{\rm i}\omega t)\,{\rm d}t", '统一为历史导出脚本使用的负指数提取约定。')
anchor=r'Equation \eqref{eq:fourier_sampling_para} is the continuous counterpart of the discrete Fourier extraction used in the post-processing.'
swap(anchor,anchor+r" \rev{For $n\ge1$, the complex peak amplitude is $\hat q_n=2C_n$, whereas $C_0$ is the mean. Thus a real signal is reconstructed as $q'=C_0+\mathrm{Re}\{\sum_{n\ge1}\hat q_n\exp({\rm i}n\omega t)\}$. Coefficients $|C_n|$ and peak amplitudes $|\hat q_n|$ differ by a factor of two; an input-normalized amplitude uses the latter.}", '补峰值振幅因子2及重构的相位符号，避免历史峰值量与数学系数混用。')
swap(r'\exp[{\rm i}(-n\omega t+\Phi_n(x,y))]',r'\exp[{\rm i}(\rev{+}n\omega t+\Phi_n(x,y))]', '与统一的负指数提取和正指数重构配套。')

anchor=r'\label{eq:hifire_spectrum_norm}'
text=text.replace(anchor,anchor,1)
needle=r'\subsection{Fast-Acoustic Receptivity}'
if needle not in text:
    # Resolve the exact existing heading without changing it.
    matches=[s for s in text.splitlines() if s.startswith(r'\subsection{') and ('Acoustic' in s or 'Unsteady' in s) and 'Parabolic' not in s]
    assert matches,matches
    needle=matches[-1]
addition=r'''\rev{For the prescribed $M_\infty=6$ and $k_\infty=3700$, the phase relation gives $c_\infty=7/6$, $\omega=4316.6667$, and $f_0=687.01884$ in solver time. The archived post-processing instead evaluates the wall maps at $666.66667$, selected from the finite-window spectrum; this is an analysis-frequency choice, not a conversion of the solver time unit.}
'''
swap(needle,needle+'\n'+addition,'明确由k/M推导的真实强迫频率与旧图后处理频率不同。')

# Previously inserted prose used "coefficient" for the legacy peak-amplitude exporter.
phrase=r'where $\hat p(f)$ is the discrete Fourier coefficient of the'
swap(phrase,r'where $\hat p(f)$ is the discrete Fourier \revdel{coefficient}\rev{peak-amplitude estimate} of the', '旧谱后处理实际使用2/N归一化峰值，修正其文字名称。')
text=text.replace('% REVISION_PENDING[PARABOLA_RE] M06: verify whether 6026.6 is Re_ref or dimensional unit Reynolds number from the production Config.cfg; do not infer dimensional density.','% REVISION_AUDITED[PARABOLA_RE] dd59 defines Re_Ref=6026.6; at L_ref=0.1 m this gives unit Re=60266 /m. Full production-grid configurations remain unlocated.')
text=text.replace('% REVISION_PENDING[HIFIRE_SCALE] R1.4: production L_ref, forcing phase/time convention, actual steps and windows still require provenance. Do not relabel output bins as forcing frequency.','% REVISION_AUDITED[HIFIRE_SCALE] L_ref=1 m is the geometry-consistent physical embedding; dd59 gives f0=687.01883768. Legacy exporter uses 666.66666667 without time-unit conversion. Actual production source revision, absolute time origin and E2/E3 configs remain unverified.')
path.write_text(text,encoding='utf-8',newline='\n')
(root/'revision/audited_text_changes.json').write_text(json.dumps(edits,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=json.loads((root/'revision/text_revision_manifest.json').read_text(encoding='utf-8'))
manifest.update(revised_tex_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),additional_audited_edits=len(edits),redline_style='Lexical additions/replacements red; unchanged text black; deleted prose red strikeout; full structural/formula deletions retained in HTML comparison.')
(root/'revision/text_revision_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
p=root/'revision/逐字修订对照.html'
report=p.read_text(encoding='utf-8')
for i,e in enumerate(edits):report=report.replace('</html>','<section><h2>A'+str(i+1)+' '+html.escape(e['reason'])+'</h2><div class="cols"><pre><del>'+html.escape(e['old'])+'</del></pre><pre>'+html.escape(e['new'])+'</pre></div></section></html>')
p.write_text(report,encoding='utf-8')
print(json.dumps(dict(audited_edits=len(edits),tex_sha256=manifest['revised_tex_sha256']),ensure_ascii=False))
