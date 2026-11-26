from pathlib import Path
import hashlib,json,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from prepare_gcl_manuscript import clean
from render_lexical_revision import render
R=Path(__file__).resolve().parents[1]
H=R/'revision/history/pre_implicit_paper';H.mkdir(exist_ok=True)
names=['cpc_new_CPCstyle_CPC_v4.tex','output/pdf/manuscript_v4_gcl_revision.pdf',
       'revision/manuscript_gcl_clean.tex','revision/逐字修订对照.html','revision/delivery_manifest.json']
for name in names:
    p=R/name;q=H/p.name
    if not q.exists():q.write_bytes(p.read_bytes())
text=(H/'manuscript_gcl_clean.tex').read_text(encoding='utf-8')
before=text;edits=[]
I=json.loads((R/'results/implicit_native/acceptance_01/analysis.json').read_text(encoding='utf-8'))
P=json.loads((R/'results/production_preflight/coarse_03/analysis.json').read_text(encoding='utf-8'))
T=json.loads((R/'results/operator_taylor/acceptance_implicit_01/analysis.json').read_text(encoding='utf-8'))
assert I['status']==P['status']==T['status']=='PASS'
def change(old,new,reason):
    global text
    assert text.count(old)==1,(reason,text.count(old))
    text=text.replace(old,new,1);edits.append(dict(old=old,new=new,reason=reason))
def sci(v):
    if v==0:return '$0$'
    a,b=f'{v:.3e}'.split('e');return '$'+a+r'\times10^{'+str(int(b))+'}$'
metrics={k:max(c['values'][k] for c in I['cases']) for k in I['cases'][0]['values']}
native=(R/'revision/implicit_verification_text.tex').read_text(encoding='utf-8')
for a,b in {'@@ACTION@@':sci(metrics['production_action_AD_relative_error']),
            '@@RESIDUAL@@':sci(metrics['coupled_true_linear_residual']),
            '@@SOLUTION@@':sci(metrics['coupled_known_solution_error']),
            '@@MPI@@':sci(max(v['relative'] for v in I['MPI_comparisons'])),
            '@@PREFLIGHT@@':P['manuscript_sentence']}.items():native=native.replace(a,b)
change(r'\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}',native+'\n\n'+r'\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}','Native implicit actions and actual geometry initialization')
old='The inherited approximate line matrices retain earlier analytic geometry derivatives. Although the nonlinear shock-acceleration entries refresh the shared primal, convergence and compatibility of these implicit routes have not been verified for the repaired metrics.'
new=r'''The DPLUR line matrices retain approximate analytic geometry derivatives. Their coefficients are prepared before the shared residual is refreshed, and each accepted update restores the conservative geometry through the same production stage. They are approximate implicit corrections, not the exact derivative used by LNS. The repaired GMRES route instead evaluates
\begin{equation}
 \bm A\bm d=\frac{\bm d}{\Delta\tau}-\mathcal F'(\bm\varphi^k)\bm d,
 \label{eq:implicit-ad-action}
\end{equation}
using the shared generated tangent at a frozen base state. This avoids finite-difference perturbations of the production state and caches. Restarted GMRES uses ten Krylov vectors, at most two restart cycles, and a true relative linear-residual tolerance of 0.1. Zero right-hand sides and exact Krylov closure are handled explicitly. A correction that fails the true-residual tolerance is rejected. Section~\ref{sec:operator-verification} gives short native entry checks; production convergence and large-CFL behavior require separate flow calculations.'''
change(old,new,'Exact AD GMRES versus approximate DPLUR; honest acceptance rule')
change('0.1.0 baseline with the supplied GCL/operator repair patch.','0.1.0 baseline with the supplied GCL/operator and implicit-route repair patch.','Identify current local patch')
change(r'\item[Programming language:] Fortran 90.',r'\item[Programming language:] Fortran, including Fortran 2003/2008 features.','State language features required by maintained source')
change('The software includes explicit and inherited implicit base-flow advancement.', 'The software includes explicit, approximate line-relaxation, and AD-Jacobian GMRES base-flow advancement.','Program summary implicit routes')
old='A planned LASTFit Part II will extend the framework to five- and eleven-species gas models and multigrid acceleration; these capabilities are outside the scope of the present software release and validation.'
change(old,'A planned LASTFit Part II will extend the framework to five- and eleven-species gas models and multigrid acceleration; these capabilities are outside the scope of the present software release and validation. The multigrid selector in the stated baseline is an unimplemented framework. The repaired runtime rejects it before grid allocation; the present GMRES route also rejects unsupported preconditioner selectors.','Reject empty multigrid and ignored preconditioner choices')
change('The repaired operator evaluated in Section~\\ref{sec:operator-verification} additionally requires the supplied \\texttt{repair\\_vs\\_dd59.patch}.',
       'The repaired operator evaluated in Section~\\ref{sec:operator-verification} additionally requires the supplied \\texttt{repair\\_vs\\_dd59.patch} in \\texttt{LASTFit\\_dd59\\_implicit\\_repair\\_source.zip}.','Current source package name')
change(r'\texttt{operator\_taylor/acceptance\_gcl\_04}',r'\texttt{operator\_taylor/acceptance\_implicit\_01}','Latest complete Taylor regression')
change('The delivered scripts contain the exact compile, link, regeneration, and test commands.', 'The delivered scripts contain the exact compile, link, regeneration, and test commands. The implicit contracts are recorded in \\texttt{implicit\\_native/acceptance\\_01}, and zero-step physical-grid checks in \\texttt{production\\_preflight/coarse\\_02}. These native checks precede, and do not replace, the production calculations.','Reproduction records for current short checks')
# Match current native Taylor figures to the already tabulated GCL-core values.
old_t=json.loads((R/'results/operator_taylor/acceptance_gcl_04/analysis.json').read_text(encoding='utf-8'))
for oldc,newc in zip(old_t['cases'],T['cases']):
    assert oldc['case']==newc['case']
    assert f"{oldc['production_E0_max']:.2e}"==f"{newc['production_E0_max']:.2e}"
    for a,b in zip(oldc['primary'],newc['primary']):assert f"{a['p_E2']:.4f}"==f"{b['p_E2']:.4f}"
change('The perturbation system is advanced explicitly in physical time using a fourth-order Adams-Bashforth scheme with lower-order startup steps,',
       'The perturbation system is advanced explicitly in physical time using a fourth-order Adams--Bashforth scheme with three classical fourth-order Runge--Kutta startup steps,','Fourth-order startup of the coupled perturbation state')
change("where $\\bm{\\phi}(\\bm{Q}')=[\\bm{R}',V',a_s']^T$ is the linearized right-hand side.",
       "where $\\bm{\\phi}(\\bm{Q}',\\tau)=[\\bm{R}',V',a_s']^T$ includes the prescribed time-dependent upstream disturbance. All three state components use the same history weights, including the shock-height equation. At a fixed base flow, the linear operator is evaluated on the weighted state and the prescribed forcing is combined at the corresponding historical times. The algebraic boundary projection then uses the forcing at the new time. The startup stages evaluate it at their Runge--Kutta stage times.",'Consistent AB forcing history and shock-height update')
temporal=json.loads((R/'results/temporal_native/acceptance_time_01/analysis.json').read_text(encoding='utf-8'))
spot=json.loads((R/'results/operator_taylor/acceptance_time_spot_01/analysis.json').read_text(encoding='utf-8'))
orders=temporal['cases'][0]['values']['oscillator_order']
para=("\\textbf{Temporal integration checks.} The repaired forcing sampler is checked against its analytic waveform for four prescribed disturbance branches at integer, half-stage, and AB-weighted history times. Four regular/polar one/four-rank configurations pass these checks and zero/small-forcing coupled-startup smoke checks. The production RK4 startup routine, AB4 weights, and harmonic sampler are also exercised on an analytically solved forced oscillator using four halved time steps; the observed orders are "+', '.join(f'{v:.3f}' for v in orders)+". This is a time-algorithm check, not physical-flow temporal convergence. After the temporal changes, two current-build Taylor configurations pass "+str(spot['direction_region_checks'])+" direction/region checks; the shared spatial primal, generated tangent, and LNS RHS/BC adapter bodies are unchanged from the complete thirteen-configuration suite. Three-dimensional perturbation coordinates are synchronized in all Cartesian components. A compatible integration marker is required to resume the repaired LNS state histories; legacy histories must be restarted. The physical temporal-refinement calculations remain separate.\n\n")
change(r'\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}',para+r'\subsection{Steady Hypersonic Viscous Flow over a Circular Cylinder}','Short temporal evidence and restart boundary')

change('Zhong and Dong applied high-order shock-fitting to three-dimensional hypersonic flow over an elliptic cone',
       'Zhong and Dong used a three-dimensional fifth-order shock-fitting scheme for hypersonic flow over a blunt 2:1 elliptic cone','Explicitly attribute the earlier three-dimensional fifth-order scheme')
change('Chen and Fu investigated implicit convergence acceleration, including line relaxation, for high-order shock-fitting',
       'Chen and Fu developed implicit convergence acceleration, including line relaxation, for high-order shock-fitting','Attribute the inherited implicit line-relaxation method')
needle='The steady base-flow solution is compared with the reference data of'
reconstruction=(r'For a dimensional ideal-air interpretation with $R^*=287.05~{\rm J\,kg^{-1}\,K^{-1}}$, these parameters give '
 r'$U_\infty^*=M_\infty\sqrt{\gamma R^*T_\infty^*}=4177.345~{\rm m\,s^{-1}}$ and, using the viscosity law in Section~3.1, '
 r'$\mu_\infty^*=1.288771\times10^{-5}~{\rm Pa\,s}$. The density and pressure reconstructed from the stated Reynolds number are '
 r'$\rho_\infty^*=\Rey\mu_\infty^*/(U_\infty^*L_{\rm ref})=1.859292\times10^{-4}~{\rm kg\,m^{-3}}$ and '
 r'$p_\infty^*=\rho_\infty^*R^*T_\infty^*=10.3000~{\rm Pa}$. These values specify a consistent dimensional embedding of the reported nondimensional case; they are not recovered historical production-input records.'+chr(10)+chr(10))
change(needle,reconstruction+needle,'Provide a reproducible dimensional parabolic freestream without claiming recovered production data')
frozen=[p for p in before.split('\n\n') if not p.lstrip().startswith('%') and any(k in p for k in ['687.018','666.666','691.057','714.286','sampling','FFT','finite-window'])]
for p in frozen:assert p in text,'Frozen frequency/sampling text changed'
assert re.findall(r'\\includegraphics[^\n]*',before)==re.findall(r'\\includegraphics[^\n]*',text)
text=text.replace(r'coarse\_02',r'coarse\_03')
# These added identifiers need legal breaks at their separators.
for name in [r'LASTFit\_dd59\_implicit\_repair\_source.zip',r'operator\_taylor/acceptance\_implicit\_01',
             r'implicit\_native/acceptance\_01',r'production\_preflight/coarse\_03',r'C02\_repair/runs/acceptance\_03']:
    broken=name.replace(r'\_',r'\_\allowbreak ').replace('/',r'/\allowbreak ')
    text=text.replace(r'\texttt{'+name+'}',r'\texttt{'+broken+'}')
baseline=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf-8')
marked,html,counts=render(baseline,text)
normalize=lambda s:re.sub(r'\s+',' ',re.sub(r'\\par\b','',s)).strip()
assert normalize(clean(marked))==normalize(text)
(R/'cpc_new_CPCstyle_CPC_v4.tex').write_text(marked,encoding='utf-8')
(R/'revision/manuscript_implicit_clean.tex').write_text(text,encoding='utf-8')
(R/'revision/逐字修订对照.html').write_text(html,encoding='utf-8')
(R/'revision/implicit_manuscript_changes.json').write_text(json.dumps(edits,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=dict(tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),counts=counts,frozen_frequency_paragraphs=len(frozen),original_figures_changed=False,production_flows_regenerated=False,implicit_native_status=I['status'],preflight_status=P['status'],Taylor_status=T['status'])
(R/'revision/implicit_manuscript_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
