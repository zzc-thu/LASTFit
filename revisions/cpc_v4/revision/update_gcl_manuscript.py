"""Evidence-derived GCL revision; lexical redline against immutable v3."""
from pathlib import Path
import csv, difflib, hashlib, html, json, re, sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare_gcl_manuscript import clean, ROOT, SNAP

baseline = (ROOT/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf-8')
before = (SNAP/'clean.tex').read_text(encoding='utf-8')
text = before
edits = []

def replace(old, new, reason):
    global text
    assert text.count(old) == 1, (reason, text.count(old), old[:100])
    text = text.replace(old, new, 1)
    edits.append(dict(reason=reason, old=old, new=new))

def between(start, end, new, reason):
    a = text.index(start); b = text.index(end, a)
    replace(text[a:b], new.rstrip()+'\n\n', reason)

def sci(v, digits=3):
    if v == 0: return '$0$'
    m, e = f'{v:.{digits-1}e}'.split('e')
    return '$'+m+r'\times10^{'+str(int(e))+'}$'

T=json.loads((ROOT/'results/operator_taylor/acceptance_gcl_04/analysis.json').read_text())
G=json.loads((ROOT/'results/C02_repair/runs/acceptance_03/analysis.json').read_text())
assert T['status']=='PASS' and T['direction_region_checks']==780
assert G['strict_free_stream_preservation']=='PASS' and len(G['cases'])==25

rows=[]
for c in T['cases']:
    cfg=c['case']; p={v['region']:v for v in c['primary']}
    equivalence=list(csv.DictReader((ROOT/'results/operator_taylor/acceptance_gcl_04'/cfg['name']/'equivalence.csv').open()))
    assert max(float(v['rms']) for v in equivalence if v['kind']=='production_entry')==0
    assert max(float(v['rms']) for v in equivalence if v['kind']=='corrected_dd59')==c['production_E0_max']
    desc=('Regular' if cfg['model']==1 else 'Polar')+', '+('supersonic' if cfg['high'] else 'subsonic')
    if cfg['twall'] != 2: desc='Polar, adiabatic'
    if cfg['scheme']==1: desc=('Regular' if cfg['model']==1 else 'Polar')+', first order'
    rows.append(f"{desc} & {cfg['np']} & {p['R_all']['p_E2']:.4f} & {p['A_all']['p_E2']:.4f} & {sci(c['production_E0_max'])} & {sci(c['LNS_entry_max'])} \\")
taylor_table=r'''\begin{table}[!htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.08}
\caption{Joint $(\bm U,H,V)$ Taylor remainder orders for the repaired source. Unless specified otherwise, fifth-order spatial discretization and an isothermal wall are used. The last two columns are maximum RMS discrepancies across the separately reported regions.}
\label{tab:native-taylor}
\begin{tabular}{@{}lrrrrr@{}}
\toprule
Configuration & Ranks & $p_2(\bm R)$ & $p_2(a_s)$ & $E_{\rm ref}$ & LNS entry \\
\midrule
'''+ '\n'.join(rows).replace(' \\',' \\\\') +r'''
\bottomrule
\end{tabular}
\end{table}'''

moving=[c for c in G['cases'] if c['case']['np']==1 and c['case']['moving']==1 and c['case']['dtfactor']==1]
rows=[]; geo=[]
for c in moving:
    m=c['metrics']; name='Regular' if c['case']['model']==1 else 'Polar'
    grid='$'+r'\times'.join(map(str,c['grid']))+'$'
    rows.append(f"{name} & {grid} & {sci(m['uniform_split_rhs:region1']['rms'])} & {sci(m['time_GCL:region1']['max'])} & {sci(m['integrated_uniform_drift:region1']['max'])}"+r' \\')
    geo.append(f"{name} & {grid} & {sci(m['cofactor_analytic_relative_error:region1']['rms'])} & {sci(m['volume_analytic_relative_error:region1']['rms'])} & {sci(m['grid_flux_analytic_error:region1']['rms'])}"+r' \\')
grid_table=r'''\begin{table}[!htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{4pt}
\renewcommand{\arraystretch}{1.08}
\caption{Moving-grid free-stream verification on one MPI rank. RHS values are RMS over physical nodes; temporal-GCL and conservative-state drift values are maximum absolute errors. All quantities are nondimensional.}
\label{tab:gcl-native}
\begin{tabular}{@{}llrrr@{}}
\toprule
Geometry & Grid & RHS RMS & Temporal GCL & State drift \\
\midrule
'''+ '\n'.join(rows)+r'''
\bottomrule
\end{tabular}
\end{table}'''
geo_table=r'''\begin{table}[!htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{4pt}
\renewcommand{\arraystretch}{1.08}
\caption{Independent analytic geometry comparisons for the moving grids in Table~\ref{tab:gcl-native}. Cofactor and volume errors are relative RMS; grid-motion flux errors are absolute RMS.}
\label{tab:gcl-geometry}
\begin{tabular}{@{}llrrr@{}}
\toprule
Geometry & Grid & Cofactors & Volume & Grid-motion flux \\
\midrule
'''+ '\n'.join(geo)+r'''
\bottomrule
\end{tabular}
\end{table}'''

replace('These results demonstrate the implemented workflow; response comparisons alone do not establish equality of the complete nonlinear and tangent discrete operators.',
        'A repaired shared nonlinear/tangent implementation is verified separately by 13 native Taylor configurations and static/moving curved-grid tests. Joint flow/shock directions give second-order Taylor remainders, and compatible-boundary inviscid tests retain uniform flow to a maximum drift of $2.220\\times10^{-15}$. The historical flow datasets have not been regenerated with this repair.',
        'Abstract: replace pending operator statement with completed and bounded native evidence')
replace(r'\item[Program version:] 0.1.0.',r'\item[Program version:] 0.1.0 baseline with the supplied GCL/operator repair patch.', 'Identify local repair without inventing a repository release')
replace(r'\item[Source revision:] \href{https://github.com/zzc-thu/LASTFit/tree/dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13}{\texttt{dd59ee8e59a3}}.',r'\item[Source revision:] \href{https://github.com/zzc-thu/LASTFit/tree/dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13}{\texttt{dd59ee8e59a3}} plus \texttt{repair\_vs\_dd59.patch}; see Section~\ref{sec:availability}.', 'Distinguish remote immutable baseline from supplied local repair')
replace('Explicit or implicit advancement computes steady base flows. Nonlinear acoustic response and LNS evolution retain perturbations of flow variables, grid motion, and shock dynamics; the tangent routines differentiate a dedicated primal implementation.',
        'The software includes explicit and inherited implicit base-flow advancement. In the repaired explicit/LNS path, nonlinear acoustic response and LNS evolution use a shared primal for flow variables, grid motion, and shock dynamics. Conservative space--time metrics and a differentiable, spatially constant LF bound preserve uniform flow in the tested inviscid subsystem.', 'Program summary: actual shared path and geometry')
replace(r'Section 4 assesses steady shock-fitting accuracy, derivative smoothness, acoustic response, LNS consistency, and polar-axis treatment for a circular cylinder, a parabolic leading edge, and a blunt cone at $1^\circ$ angle of attack.',
        'Section 4 first verifies the repaired discrete operator and geometry, then presents the historical circular-cylinder, parabolic-leading-edge, and inclined blunt-cone benchmarks.', 'Roadmap includes new subsection')

replace('Thus the grid velocity is $\\bm{x}_\\tau=\\bm{n}_wVg$. The metric time derivative appearing in the transformed equations is obtained from',
        'Thus the grid velocity is $\\bm{x}_\\tau=\\bm{n}_wVg$. In the continuous coordinate transformation, the metric time derivative satisfies', 'Distinguish continuous identity from discrete temporal metric')
replace('Consequently, $H$ affects the grid location and metrics, while $V$ affects the moving-grid flux through $\\eta_t$,',
        'Consequently, $H$ affects the grid location and metrics, while $V$ enters the temporal metrics and moving-grid flux. For the $\\eta$ direction,', 'Grid motion can induce all discrete temporal cofactors')
replace('Equation \\eqref{eq:sf-system} defines the coupling implemented in LASTFit:',
        'The discrete spatial and temporal metrics are constructed jointly as described in Appendix~\\ref{app:gcl-metrics}. Equation \\eqref{eq:sf-system} defines the coupling implemented in LASTFit:', 'Link actual conservative metrics')

between('The transformed equations are discretized in conservative form in the smooth post-shock domain.',
        'The fifth-order interior upwind derivatives follow', r'''The transformed equations are discretized in conservative form in the smooth post-shock domain. For the $\xi$ direction, define the contravariant velocity and acoustic speed by $U_\xi=\xi_xu+\xi_yv+\xi_zw+\xi_t$ and $c_\xi=c|\nabla\xi|$, respectively. A smooth local wave-speed estimate is
\begin{equation}
 \sigma_{\xi,\ell}=\frac{\sqrt{U_{\xi,\ell}^2+\delta^2c_{\xi,\ell}^2}+c_{\xi,\ell}}{J_\ell},
 \qquad \delta=0.05,
 \label{eq:lf-smooth}
\end{equation}
where $\ell$ runs over the $N$ physical nodes and $J>0$ is the inverse mapping Jacobian. The square root regularizes $|U_\xi|$. The repaired linear-upwind branch uses a spatially constant, differentiable global bound:
\begin{equation}
 \alpha_\xi=\left(\sum_{\ell=1}^{N}\sigma_{\xi,\ell}^{p_g}\right)^{1/p_g},
 \qquad p_g=\max\!\left(16,2\lceil\log_2N\rceil\right),\qquad
 \hat{\bm F}^{\pm}=\tfrac12(\hat{\bm F}\pm\alpha_\xi\bm U).
 \label{eq:lf-global}
\end{equation}
Thus $\max_\ell\sigma_{\xi,\ell}\le\alpha_\xi\le\sqrt{2}\max_\ell\sigma_{\xi,\ell}$, independently of grid size. The exponent $p_g$ is fixed for a given grid. A global maximum is used only for floating-point scaling of the norm. The same construction is applied in the other directions.

The coefficient is recomputed from the current state and geometry at every stage; it is constant in space, not frozen in the tangent. Its derivative includes the MPI reduction:
\begin{equation}
\begin{aligned}
 \sigma_\xi'&=\frac{U_\xi U_\xi'+\delta^2c_\xi c_\xi'}{J\sqrt{U_\xi^2+\delta^2c_\xi^2}}
 +\frac{c_\xi'}J-\frac{\sigma_\xi J'}J,\\
 \alpha_\xi'&=\sum_{\ell=1}^{N}\left(\frac{\sigma_{\xi,\ell}}{\alpha_\xi}\right)^{p_g-1}\sigma_{\xi,\ell}'.
\end{aligned}
 \label{eq:lf-tangent}
\end{equation}
For uniform $\bm U$, the split-flux dissipation vanishes. Compatibility of the central metrics alone does not ensure this property for an upwind scheme \citep{ZhuHu19}. Here it is obtained with the global bound in Eq.~\eqref{eq:lf-global}, rather than that reference's local-difference WENO construction. The advective time-step radius uses $J\alpha_\alpha$ in direction $\alpha$, with the volume-change rate included in the bound. Increased dissipation and global communication must be assessed in production accuracy and timing studies.''', 'Replace old local LF description with exact differentiable global bound')

replace('Metric terms are evaluated on the instantaneous shock-fitting grid. The LNS module differentiates a dedicated primal residual with these metric dependencies; equivalence to the production nonlinear residual must also include its boundary and polar branches.',
        'Metric terms are evaluated on the instantaneous shock-fitting grid using the conservative potentials in Appendix~\\ref{app:gcl-metrics}. The nonlinear RK stages and LNS tangent use the same primal geometry, flux, boundary projection, and polar continuation. Verification of these entries is reported in Section~\\ref{sec:operator-verification}.', 'Spatial method shared implementation')
between('The incoming acoustic characteristic is therefore adjusted through the static-pressure relaxation condition',
        'For cone-like grids,', r'''The incoming acoustic characteristic is therefore adjusted through the static-pressure relaxation condition
\begin{equation}
 L_-=K_{\rm out}(1-M_{n,\rm rel}^2)\frac{p-p_\infty}{\rho c},\qquad
 p_\infty=\frac{1}{\gamma M_\infty^2},\qquad K_{\rm out}=0.25,
 \label{eq:outlet-repair}
\end{equation}
for the subsonic outflow branch, where
\begin{equation}
 \bm n=\frac{\nabla\xi}{|\nabla\xi|},\qquad
 M_{n,\rm rel}=\frac{\bm u\cdot\bm n+\xi_t/|\nabla\xi|}{c}.
\end{equation}
The target pressure follows the $\rho_\infty^*U_\infty^{*2}$ scale used in Eq.~\eqref{eq:fluxes}. The normalized incoming left eigenvector is chosen so that $\bm l_-\delta\bm U=\delta p/(\rho c)-\bm n\cdot\delta\bm u$ and $\bm l_-\bm r_-=1$. The boundary-normal split-flux derivative is corrected by $\bm r_-(L_--\chi_-)/J$, where $\chi_-$ is its characteristic amplitude after subtracting the differentiated metric contribution. Outgoing characteristics remain unchanged. For $M_{n,\rm rel}\ge1$, the original split derivative is retained. Mesh motion shifts the eigenvalues; the Euler eigenvectors use the physical velocity $\bm u\cdot\bm n$. The characteristic basis is detailed in Appendix~\ref{app:characteristic}, and the native checks include the zero-pressure-difference, relaxation, and supersonic pass-through limits.''', 'Outlet target normalization, ALE branch and eigenvector scaling')
replace('This treatment removes the coordinate singularity in cone-like grids without placing a physical grid point on the polar axis.',
        'This treatment removes the coordinate singularity in cone-like grids without placing a physical grid point on the polar axis. Cartesian conservative and primitive components are continued as Cartesian components; their radial derivatives change sign. The repaired nonlinear and tangent paths use identical half-turn communication and parity maps for flow variables, shock variables, and transformed fluxes. Ghosts of $H$ and $V$ are refreshed before reconstructing the grid.', 'Polar branch shared continuation and metric refresh')
replace('The detailed line unknowns and the corresponding block structure are given in \\ref{app:implicit-lns-details}.',
        'The detailed line unknowns and the corresponding block structure are given in \\ref{app:implicit-lns-details}. The inherited approximate line matrices retain earlier analytic geometry derivatives. Although the nonlinear shock-acceleration entries refresh the shared primal, convergence and compatibility of these implicit routes have not been verified for the repaired metrics.', 'Do not extend explicit operator acceptance to inherited implicit paths')
between('The first equation contains perturbations of the transformed residual and its moving-grid metrics.',
        'The perturbation system is advanced explicitly', r'''The first equation contains perturbations of the transformed residual and its moving-grid metrics. The second equation is $H'_\tau=V'$, and the third contains perturbations of the shock acceleration. In Eq.~\eqref{eq:lns}, $\bm R$ and $a_s$ are evaluated by the shared \texttt{sf\_coupled\_primal} routine. The production nonlinear stage calls this primal, while the LNS stage calls its generated tangent. Geometry, Rankine--Hugoniot and wall projection, outlet correction, and polar communication are included in this path. The block form in Appendix~\ref{app:implicit-lns-details} defines the coupling, and Section~\ref{sec:operator-verification} reports the corresponding entry and Taylor checks.

The tangent residual and shock acceleration are evaluated as Jacobian actions without assembling a dense global matrix. Forward tangent sources are generated locally with TAPENADE 3.16 from the maintained flow, geometry, and boundary primals. The regeneration script records the active inputs, outputs, differentiation heads, tool hash, and generated-source hashes. Linear difference/communication callbacks and the global LF reduction have explicit tangent maps. Generated derivative algebra is not edited by hand.

The LNS boundary data are the first-order perturbations of the shock, wall, and outlet conditions about the base state. At the shock, the prescribed upstream disturbance enters the tangent Rankine--Hugoniot relation. Wall velocity perturbations satisfy no slip, with the thermal perturbation determined by the selected wall model. The tangent also retains the state and geometry dependence of the outlet correction and the $H'$- and $V'$-dependent space--time metrics.''', 'Replace independent-AD warning with actual shared implementation and reproducible regeneration')

intro=(ROOT/'revision/gcl_verification_intro.tex').read_text(encoding='utf-8').replace('@@TAYLOR_TABLE@@',taylor_table).replace('@@GRID_TABLE@@',grid_table)
intro=intro.replace('They assess geometric approximation, not the spatial convergence of a viscous flow solution.', 'Table~\\ref{tab:gcl-geometry} reports these independent errors. They assess geometric approximation, not the spatial convergence of a viscous flow solution.\n\n'+geo_table+'\n\n')
anchor=text.index(r'\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}')
text=text[:anchor]+intro+'\n\n'+text[anchor:]
edits.append(dict(reason='New evidence-derived native verification subsection and tables',old='',new=intro))

replace('This paper refers to repository revision \\href{https://github.com/zzc-thu/LASTFit/tree/dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13}{\\texttt{dd59ee8e59a3}}, identified as version 0.1.0 in the citation metadata.',
        'The immutable baseline is repository revision \\href{https://github.com/zzc-thu/LASTFit/tree/dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13}{\\texttt{dd59ee8e59a3}}, identified as version 0.1.0 in the citation metadata. The repaired operator evaluated in Section~\\ref{sec:operator-verification} additionally requires the supplied \\texttt{repair\\_vs\\_dd59.patch}. This patch is not part of the cited baseline commit. Its manifest identifies all changed sources and the verified production executable.', 'Source provenance excludes unsupported claim that repair is on GitHub')
replace('Nonlinear continuation reads rank-matched flow and shock records',
        'The native verification reported here was built on Windows with Intel Fortran, Intel MPI 2021.11, and MKL, using \\texttt{/Od /fpp /heap-arrays /traceback /Qmkl /check:bounds}. This checked build is separate from the documented Linux target and supplies no optimized timing result. The delivered scripts contain the exact compile, link, regeneration, and test commands. Taylor records are in \\texttt{operator\\_taylor/acceptance\\_gcl\\_04}; geometric records are in \\texttt{C02\\_repair/runs/acceptance\\_03}.\n\nNonlinear continuation reads rank-matched flow and shock records', 'Actual tested build and numerical evidence record locations')
replace('These demonstrations establish the reported application scope; observed grid order, full discrete tangent consistency, and three-dimensional LNS response accuracy require separate quantitative evidence.',
        'The repaired shared primal and tangent additionally pass the reported native directional tests. Conservative space--time metrics and a spatially constant differentiable LF bound retain uniform flow on the tested static and moving curved grids. These operator and geometric results complement the historical flow demonstrations; viscous solution convergence and three-dimensional LNS response accuracy require their own production evidence.', 'Conclusion reflects verified repair without fabricating new physical validation')
replace('These equations specify verification criteria, not completed Taylor-test results.',
        'In the repaired path, the production entry calls the shared primal, so the first two implementations are no longer independent. A separate global-array reference $\\mathcal F_{\\rm ref}$ provides the additional base-state check $E_{\\rm ref}=\\|\\mathcal F_{\\rm ref}(\\bm Q_0)-\\mathcal F_{\\rm AD}(\\bm Q_0)\\|$. Section~\\ref{sec:operator-verification} reports this reference discrepancy separately from the production-entry check and the shared-primal Taylor remainders.', 'Taylor appendix separates independent base-state reference from primal Taylor test')
metrics=(ROOT/'revision/gcl_metrics_appendix.tex').read_text(encoding='utf-8')
replace(r'\begin{thebibliography}{00}',metrics+'\n\n'+r'\begin{thebibliography}{00}', 'Explicit discrete conservative metric definition')
refs=r'''\bibitem[Abe et al.(2014)]{Abe14}
Y. Abe, T. Nonomura, N. Iizuka, K. Fujii,
Geometric interpretations and spatial symmetry property of metrics in the conservative form for high-order finite-difference schemes on moving and deforming grids,
Journal of Computational Physics 260 (2014) 163--203.
\href{https://doi.org/10.1016/j.jcp.2013.12.019}{doi:10.1016/j.jcp.2013.12.019}.

\bibitem[Zhu and Hu(2019)]{ZhuHu19}
Y. Zhu, X. Hu,
Free-stream preserving linear-upwind and WENO schemes on curvilinear grids,
Journal of Computational Physics 399 (2019) 108907.
\href{https://doi.org/10.1016/j.jcp.2019.108907}{doi:10.1016/j.jcp.2019.108907}.

'''
replace(r'\end{thebibliography}',refs+r'\end{thebibliography}', 'Two verified primary geometric/free-stream references')
text=text.replace('% REVISION_PENDING[OUTLET] R1.6: verify target-pressure normalization and characteristic scaling against both branches before editing the formula or claiming agreement.', '% REVISION_VERIFIED[OUTLET_GCL] Shared repaired explicit/LNS path; native evidence in acceptance_gcl_04 and C02_repair/acceptance_03. Legacy production datasets and implicit solver acceptance remain separate.')
# elsarticle's appendix references already expand to "Appendix <letter>".
text=text.replace(r'Appendix~\ref{app:',r'\ref{app:')

# Freeze all paragraphs concerning the historical acoustic frequency/sampling.
frozen=[p for p in before.split('\n\n') if not p.lstrip().startswith('%') and any(k in p for k in ('687.018','666.666','691.057','714.286','sampling','FFT','finite-window'))]
frozen += [p for p in before.splitlines() if p.startswith('% REVISION_AUDITED[HIFIRE_SCALE]')]
for p in frozen:
    assert p in text, 'Frozen frequency/sampling paragraph changed: '+p[:110]
assert re.findall(r'\\includegraphics[^\n]*',before)==re.findall(r'\\includegraphics[^\n]*',text)

def units(s):
    out=[];i=0
    while i<len(s):
        m=re.match(r'\\begin\{(equation\*?|table\*?|figure\*?)\}',s[i:])
        if m:
            end='\\end{'+m[1]+'}';j=s.index(end,i)+len(end)
            out.append(s[i:j]);i=j;continue
        if s[i]=='$':
            j=i+1
            while j<len(s) and (s[j]!='$' or s[j-1]=='\\'):j+=1
            assert j<len(s)
            out.append(s[i:j+1]);i=j+1;continue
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
    if token.startswith(r'\begin{equation'):
        return '\\begin{revision}\n'+token+'\n\\end{revision}'
    if token.startswith((r'\begin{table',r'\begin{figure')):
        i=token.index('\n');j=token.rfind(r'\end{')
        return token[:i]+'\n\\begin{revision}\n'+token[i+1:j]+'\\par\n\\end{revision}\n'+token[j:]
    if re.match(r'\\(?:begin|end|label|bibitem|appendix|item|centering|FloatBarrier|vspace|setlength|renewcommand)\b', token):return token
    m=re.fullmatch(r'(\\(?:sub)*section\*?)(\[[^]]*\])?\{(.*)\}',token,re.S)
    if m:return m[1]+(m[2] or '')+'{\\rev{'+m[3]+'}}'
    return r'\rev{'+token+'}'

bp,bb=baseline.split(r'\begin{document}',1)
np,nb=text.split(r'\begin{document}',1)
chunks=[];htmlold=[];htmlnew=[];counts={'kept':0,'inserted':0,'deleted':0}
def blocks(s):
    # Stable equal-line anchors avoid quadratic matching of an entire paper's
    # repeated spaces; display equations and floats remain indivisible.
    pattern=r'\\begin\{(equation\*?|table\*?|figure\*?)\}.*?\\end\{\1\}'
    result=[]; pos=0
    for m in re.finditer(pattern,s,re.S):
        result.extend(s[pos:m.start()].splitlines(keepends=True))
        result.append(m[0]);pos=m.end()
    result.extend(s[pos:].splitlines(keepends=True))
    return result

def append_diff(old,new):
    a,b=units(old),units(new)
    for tag,i,j,k,l in difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
        gone=''.join(a[i:j]);added=''.join(b[k:l])
        if tag=='equal':
            chunks.append(added);htmlold.append(html.escape(gone));htmlnew.append(html.escape(added));counts['kept']+=j-i
        else:
            if tag in ('delete','replace'):
                htmlold.append('<del>'+html.escape(gone)+'</del>');counts['deleted']+=j-i
            if tag in ('insert','replace'):
                chunks.extend(red(t) for t in b[k:l]);htmlnew.append('<ins>'+html.escape(added)+'</ins>');counts['inserted']+=l-k

aa,bb2=blocks(bb),blocks(nb)
for tag,i,j,k,l in difflib.SequenceMatcher(None,aa,bb2,autojunk=False).get_opcodes():
    old=''.join(aa[i:j]);new=''.join(bb2[k:l])
    if tag=='equal':
        chunks.append(new);htmlold.append(html.escape(old));htmlnew.append(html.escape(new));counts['kept']+=len(units(new))
    else:append_diff(old,new)
marked=np+r'\begin{document}'+''.join(chunks)
def normalized(s):return re.sub(r'\s+',' ',re.sub(r'\\par\b','',s)).strip()
assert normalized(clean(marked))==normalized(text), 'Redline changes clean content'
(ROOT/'cpc_new_CPCstyle_CPC_v4.tex').write_text(marked,encoding='utf-8',newline='\n')
(ROOT/'revision/manuscript_gcl_clean.tex').write_text(text,encoding='utf-8',newline='\n')
(ROOT/'revision/gcl_manuscript_changes.json').write_text(json.dumps(edits,ensure_ascii=False,indent=2),encoding='utf-8')
page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>CPC v4相对v3逐词修订</title><style>body{font:15px/1.5 Microsoft YaHei,sans-serif;margin:24px}.cols{display:grid;grid-template-columns:1fr 1fr;gap:20px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:13px/1.5 Consolas,monospace;background:#f7f7f7;padding:12px}del{color:#d00000;text-decoration:line-through}ins{color:#d00000;text-decoration:none}</style><h1>相对v3的完整逐词修订对照</h1><p>左：v3，红色删除线为删减或替换；右：当前v4，仅新增和替换为红色，保留内容为黑色。公式及浮动表作为完整LaTeX单元处理。主PDF不重复排入已删除文字。原图及频率采样说明保持不变。</p><div class="cols"><pre>'''+''.join(htmlold)+'</pre><pre>'+''.join(htmlnew)+'</pre></div></html>'
(ROOT/'revision/逐字修订对照.html').write_text(page,encoding='utf-8')
figs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'Figure').iterdir() if p.is_file()}
manifest=dict(counts=counts,baseline_sha256=hashlib.sha256((ROOT/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_bytes()).hexdigest(),tex_sha256=hashlib.sha256((ROOT/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),frozen_frequency_paragraphs=len(frozen),original_figures=figs,evidence_sources=['results/operator_taylor/acceptance_gcl_04/analysis.json','results/C02_repair/runs/acceptance_03/analysis.json'],code_modified_in_this_manuscript_step=False,production_flow_regenerated=False)
(ROOT/'revision/gcl_manuscript_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'edits':len(edits),'redline_tokens':counts,'frozen_paragraphs':len(frozen),'figures':len(figs),'tex_sha256':manifest['tex_sha256']},ensure_ascii=False,indent=2))
