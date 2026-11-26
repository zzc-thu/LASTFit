"""Extend the frozen pointwise clean manuscript, then redline against v3."""
from pathlib import Path
import sys,json,hashlib,shutil,re,difflib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
from render_lexical_revision import render,units,red
from prepare_gcl_manuscript import clean,argument
hist=R/'revision/history/pre_reused_results_20261126'
hist.mkdir(parents=True,exist_ok=True)
for name in ['cpc_new_CPCstyle_CPC_v4.tex','revision/逐字修订对照.html','revision/reviewer_progress.json','revision/delivery_manifest.json']:
    p=R/name;q=hist/p.name
    if not q.exists():shutil.copy2(p,q)
s=(R/'revision/manuscript_pointwise_clean.tex').read_text(encoding='utf-8')
changes=[]
def replace(old,new,ids):
    global s
    assert s.count(old)==1,old[:100]
    s=s.replace(old,new,1);changes.append(dict(review_ids=ids,old=old,new=new))

replace('The subsequent validation figures use the converged implicit solution.',
        'The wall-pressure comparison below uses the historical implicit solution. The released temperature checkpoint is identified separately.', ['R1.9b'])
replace('while the temperature contours assess the fitted shock location, thermal boundary layer, and high-temperature region near the nose.',
        'while the released temperature field supplies the separate diagnostics described below.', ['R1.9b','R1.M09'])
old=next(m[0] for m in re.finditer(r'\\begin\{figure\}.*?\\end\{figure\}',s,re.S) if r'\label{fig:cylinder_compare}' in m[0])
new=r"""\begin{figure}[!htbp]
  \centering
  \begin{minipage}[c]{0.47\textwidth}
    \centering
    \subfigure[]{\label{fig:cylinder_cp}\includegraphics[width=\linewidth]{Figure/Compare_Cp_round3D.png}}
    \\[1.0em]
    \subfigure[]{\label{fig:cylinder_heat}\includegraphics[width=\linewidth]{figures_new/short_completion/cylinder_reference_heatflux.pdf}}
  \end{minipage}\hfill
  \begin{minipage}[c]{0.47\textwidth}
    \centering
    \subfigure[]{\label{fig:cylinder_t}\includegraphics[width=0.94\linewidth]{figures_new/short_completion/cylinder_temperature_fullfield.pdf}}
  \end{minipage}
  \caption{Steady hypersonic viscous flow over a circular cylinder: (a) wall pressure coefficient compared with \citet{Zhong98}; (b) normalized wall heat-transfer distribution compared with the spectral result and experimental symbols reproduced in Figure~8 of \citet{Kopriva94}; (c) temperature contours at $T/T_\infty=4.25,4.50,\ldots,7.50$ in a shared spatial window. Red solid lines are extracted from the released field; blue dashed lines follow the resolvable strokes in the lower numerical half of Figure~16 in \citet{Zhong98}, including return branches and downstream segments. Merged source bands remain gaps. A single geometry-based scan calibration using stroke centres is used; no reference isotherm is aligned individually to the present result.}
  \label{fig:cylinder_compare}
\end{figure}"""
replace(old,new,['R1.9b','R1.M09'])
needle=r'\subsection{Steady and Unsteady Flow over a Parabolic Leading Edge}'
paragraph=r'''The released $101\times61\times20$ cylinder checkpoint supplies the thermal comparisons in Figure~\ref{fig:cylinder_compare}(b,c); the historical pressure curves are retained separately. At the isothermal wall, the angular heat-transfer distribution is evaluated from the outward normal temperature gradient. The five-point fourth-order endpoint derivative is divided by the matching coordinate derivative on the nonuniform normal grid. For constant wall conductivity, $Q(\theta)/Q(0)=\partial_nT(\theta)/\partial_nT(0)$. Each numerical profile is normalized by its own stagnation heat flux $Q_s$; the experimental symbols use the published spectral stagnation value. Eight separately identifiable experimental markers and the continuous spectral curve are read from Figure~8 of \citet{Kopriva94}. The normalized numerical-profile RMS difference is about $6.8\times10^{-3}$ over $2^\circ\le\theta\le88^\circ$, with a range-relative discrepancy of approximately $0.8\%$. The reproduced experimental points lie above both numerical profiles over much of this interval; no experimental uncertainty is inferred from their image reading.

The temperature comparison in Figure~\ref{fig:cylinder_compare}(c) uses all fourteen levels of Figure~16 in \citet{Zhong98}. Its lower half is the fifth-order numerical result; the upper half instead shows Kopriva's spectral result and is excluded. Both datasets use the same coordinate window, $-0.54\le(x-x_n)/R\le1.00$ and $-2.70\le y/R\le0$, with equal axis scaling. A single affine scan calibration uses the centres of resolved lower-half wall and outlet strokes and the stagnation axis; the wall-stroke-centre RMS deviation is $0.38$ source pixel. The finite width of the printed wall stroke is accounted for when using its visible inner edge. The reference extraction retains resolvable returning branches and downstream segments rather than only selected upstream arcs. Printed labels are bridged locally from adjacent reference segments. Near-wall bands in which individual strokes have merged remain gaps; no part is completed from a computed contour. The released field gives a stagnation shock stand-off distance $\Delta/R=0.4855$. This comparison assesses temperature-contour shape qualitatively, not a temperature-field norm or an experimental uncertainty estimate.

'''
replace(needle,paragraph+needle,['R1.9b','R1.M09'])
replace(r'The RRE of $0.147\%$ corresponds to a small fraction of the total pressure-coefficient variation.',
        r'The RRE of $0.147\%$ corresponds to a small fraction of the total pressure-coefficient variation. At the 47 numerical-reference points, the largest absolute difference is $6.776\times10^{-3}$ at $\theta=74.40^\circ$. This pointwise comparison uses the archived numerical curve, not a new extraction of experimental points.', ['R1.9b'])
cone_old=r'The lower axes of Figure \ref{fig:cone_pressure_compare} expose the signed discrepancies at the reference stations. These differences include reference digitization and interpolation; the figure alone does not identify their physical or discretization origin.'
cone_new=r'''The lower axes of Figure \ref{fig:cone_pressure_compare}(a,b) expose the signed pressure discrepancies. Figure~\ref{fig:cone_pressure_compare}(c) compares the windward-minus-leeward pressure difference, $\Delta\bar p_w=(p_{w,\mathrm{wind}}-p_{w,\mathrm{lee}})/p_\infty$, with the corresponding difference from \citet{Li08}. The solid numerical curves, rather than the open symbols for another shock-fitting code, are traced from the native bitmap of that paper's Figure~3. Each panel is calibrated independently using its labeled major ticks. Each reference pressure curve is reconstructed independently before subtraction; the present difference uses the original shared physical stations without filtering. The comparison metrics use 61 uniformly spaced stations over $0.05\le s/r_n\le3.05$, without extrapolation. The digitized pressure-difference comparison gives MAE $0.0300$, RMS $0.0359$, and a range-relative discrepancy of approximately $2.6\%$. Changing the source-curve reconstruction resolution gives about $2.6$--$2.7\%$. One vertical source pixel corresponds to a pressure increment of approximately $0.054$, so the small downstream discrepancy should be interpreted within the graphical reading precision. It is not experimental uncertainty.'''
replace(cone_old,cone_new,['R1.9a'])
old=r'''  \caption{Blunt-cone wall-pressure comparison: (a) leeward and (b) windward meridians. Upper axes compare the archived present curves with \citet{Li08}; lower axes show present-minus-reference values after linear interpolation to the reference stations. Differences include digitization and interpolation effects.}'''
new=r'''  \\[0.5em]
  \subfigure[]{\label{fig:cone_asymmetry}\includegraphics[width=0.65\textwidth]{figures_new/short_completion/cone_primary_asymmetry.pdf}}
  \caption{Blunt-cone wall-pressure comparison: (a) leeward and (b) windward meridians, using the re-extracted solid curves of \citet{Li08}. Lower axes show present-minus-reference values. (c) Windward-minus-leeward differences, obtained by subtracting pressures at common physical stations. The reference line is reconstructed from each pressure curve independently; the difference itself is not filtered.}'''
replace(old,new,['R1.9a'])
replace('figures_new/pointwise/cone_leeward.pdf','figures_new/short_completion/cone_primary_leeward.pdf',['R1.9a'])
replace('figures_new/pointwise/cone_windward.pdf','figures_new/short_completion/cone_primary_windward.pdf',['R1.9a'])
replace('is evaluated over the full common range after linearly interpolating the present curve to the reference sampling locations.',
        'is evaluated on the declared common physical grid after re-extracting the solid reference curves.', ['R1.9a'])
replace(r'$P_w/P_\infty$ & Leeward & $[0.0133,\,3.1933]$ & 60 & 0.339 & 0.362 & $0.822\%$ \\',
        r'$P_w/P_\infty$ & Leeward & $[0.05,\,3.05]$ & 61 & 0.182 & 0.213 & $0.481\%$ \\', ['R1.9a'])
replace(r'$P_w/P_\infty$ & Windward & $[0.0533,\,3.0800]$ & 54 & 0.123 & 0.155 & $0.351\%$ \\',
        r'$P_w/P_\infty$ & Windward & $[0.05,\,3.05]$ & 61 & 0.203 & 0.245 & $0.552\%$ \\', ['R1.9a'])
bib=r'''\bibitem[Kopriva(1994)]{Kopriva94}
D. A. Kopriva,
Spectral Solution of the Viscous Blunt Body Problem. II: Multidomain Approximation,
ICASE Report 94-73, NASA Contractor Report 194971 (1994).
\url{https://ntrs.nasa.gov/citations/19950010852}.

'''
replace(r'\bibitem[Tewfik',bib+r'\bibitem[Tewfik',['R1.9b'])
replace(r'The archived wall maps use the discrete spectral peak at $f_{\rm a}=666.66667$. Its offset from $f_0$ reflects the finite frequency resolution set by the number of sampled frames and their sampling interval.',
        r'The archived wall maps retain $f_{\rm a}=666.66667$ as their finite-window analysis frequency. The frame count and sampling interval determine the spectral resolution; neither changes the prescribed forcing phase.', ['R1.4b'])
needle='\\subsection{Fast-Acoustic Receptivity}\n'
pos=s.index(needle)+len(needle)
end=s.index('\n\n',pos)
timepara=r'''The plotted output time is the file-order coordinate $t_m=m\Delta t_s$, with $m=0,\ldots,N-1$ and $\Delta t_s=2.0\times10^{-4}$. The historical exporters sort the saved frames and assign this coordinate from their ordinal positions. The nonlinear and perturbation writers share a file counter, which both writers increment during an output event. Consequently, frame identifiers separated by two do not imply twice the physical sampling interval. The 45-frame E-4 record spans relative times $0\le t_m\le0.0088$; its last 23 frames span $0.0044\le t_m\le0.0088$. These relative labels do not identify the absolute forcing start time or demonstrate downstream periodicity. No time-unit conversion from $687.01884$ to $666.66667$ is established by this indexing convention.'''
s=s[:end]+'\n\n'+timepara+s[end:]
changes.append(dict(review_ids=['R1.4b','R1.4c'],old='',new=timepara))
old='The supplied guides include complete staging commands for each primary example. Compiler and library settings are configurable through the supplied build system.'
new=old+r'''

A separate interface repair imports MPI routines and constants directly from the \texttt{mpi} module and initializes the packed input buffers. Native input-only checks cover 33 full configurations and 55 input or derived quantities. The 39 checks include one/four-rank comparisons and comparison with the parent build; all checked values agree exactly. GNU Make 4.4.1 dry runs parse both the stated baseline and the normalized dependency rule. Native GNU Fortran/Open MPI compilation remains unverified; these checks supply no performance measurements.'''
replace(old,new,['R1.8'])

base=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf-8')
marked,page,counts=render(base,s)
# Retained words in every existing caption stay black, even when the plate changes.
def figure_blocks(text):
    result={}
    for match in re.finditer(r'\\begin\{figure\}.*?\\end\{figure\}',text,re.S):
        labels=re.findall(r'\\label\{([^}]+)\}',match[0])
        if labels and r'\caption{' in match[0]:result[labels[-1]]=match
    return result

def caption(text):
    i=text.index(r'\caption{')+len(r'\caption');arg,end=argument(text,i);return i,arg,end

oldfig=figure_blocks(base);caption_overrides=[]
for label,newmatch in figure_blocks(s).items():
    if label not in oldfig:continue
    newblock=newmatch[0];oldblock=oldfig[label][0]
    if oldblock==newblock:continue
    _,oldcap,_=caption(oldblock);idx,newcap,end=caption(newblock)
    parts=[];aa,bb=units(oldcap),units(newcap)
    for tag,i,j,k,l in difflib.SequenceMatcher(None,aa,bb,autojunk=False).get_opcodes():
        parts.extend(bb[k:l] if tag=='equal' else [red(t) for t in bb[k:l]])
    custom=newblock[:idx+1]+''.join(parts)+newblock[end-1:]
    match=figure_blocks(marked)[label]
    marked=marked[:match.start()]+custom+marked[match.end():]
    caption_overrides.append(label)
if clean(marked)!=s:
    (R/'tmp/reused_lexical_clean_diff.txt').write_text(''.join(difflib.unified_diff(s.splitlines(True),clean(marked).splitlines(True))),encoding='utf-8')
    canonical=lambda value:re.sub(r'\s+',' ',re.sub(r'\\par\b','',value)).strip()
    assert canonical(clean(marked))==canonical(s),'Lexical markup changed clean manuscript'
assert '5.26\\%' not in s and '5.262' not in s
assert s.count('$0.147\\%$')==2
dest=R/'revision/manuscript_reused_results_clean.tex'
dest.write_text(s,encoding='utf-8')
(R/'cpc_new_CPCstyle_CPC_v4.tex').write_text(marked,encoding='utf-8')
(R/'revision/逐字修订对照.html').write_text(page,encoding='utf-8')
(R/'revision/reused_results_manuscript_changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2),encoding='utf-8')
record=dict(clean_manuscript=str(dest.relative_to(R)),clean_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
 marked_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),lexical_counts=counts,caption_word_level_overrides=caption_overrides,changes=len(changes),
 historical_pressure_curve_and_table_unchanged=True,frequency_and_FFT_recomputed=False,production_runs_launched=False)
(R/'revision/reused_results_manuscript_manifest.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
print(json.dumps(record,indent=2))
