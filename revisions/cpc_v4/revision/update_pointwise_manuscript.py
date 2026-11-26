from pathlib import Path
import json,hashlib,re,sys,shutil
R=Path(__file__).resolve().parents[1];D=R/'revision';H=D/'history/pre_pointwise_02'
H.mkdir(parents=True,exist_ok=True)
for name in ['cpc_new_CPCstyle_CPC_v4.tex','revision/manuscript_implicit_clean.tex','revision/逐字修订对照.html',
 'revision/implicit_paper_delivery.json','revision/delivery_manifest.json','README.md','output/pdf/manuscript_v4_implicit_revision.pdf']:
    p=R/name;q=H/p.name
    if not q.exists():shutil.copy2(p,q)
text=(H/'manuscript_implicit_clean.tex').read_text(encoding='utf-8');before=text;changes=[]
sys.path.insert(0,str(D));from render_lexical_revision import render
from prepare_gcl_manuscript import clean
def T(s):return s.replace('@',chr(92))
def change(old,new,ids):
    global text
    old=T(old);new=T(new);assert text.count(old)==1,(ids,text.count(old),old[:90])
    text=text.replace(old,new,1);changes.append(dict(IDs=ids,old=old,new=new))
paths={'Compare_P.png':'parabola_p','Compare_W.png':'parabola_w',
 'Compare_dpdx.png':'parabola_dp','dp2dx2.png':'parabola_d2p','Compare_P_M6A1_leeward.png':'cone_leeward',
 'Compare_P_M6A1_windward.png':'cone_windward','hifire_normal_profiles.png':'hifire_normal_profiles'}
for source,target in paths.items():change('Figure/'+source,'figures_new/pointwise/'+target+'.pdf','R1.9a/9b/M07/M08/M10')
change('@includegraphics[width=0.43@textwidth]{Figure/mesh_M6A1.png}',
 '@includegraphics[width=0.48@textwidth]{figures_new/pointwise/cone_grid.pdf}','R1.2b/M09')
change('@includegraphics[width=0.41@textwidth,trim=55 40 250 40,clip]{Figure/Contour_M6A1.png}',
 '@includegraphics[width=0.48@textwidth]{figures_new/pointwise/cone_pressure_surface.pdf}','R1.2b/M09')
change('The experimental measurements provide an additional graphical reference,',
 'The experimental measurements, reported in the circular-cylinder literature by @citet{Tewfik60} and reproduced by @citet{Zhong98}, provide an additional graphical reference,','R1.9b: experimental source citation only; original comparison and table retained')
change('The first and second pressure derivatives are reconstructed from the same two-dimensional shock-fitting base flow by local polynomial fitting in physical coordinates and are evaluated over the same leading-edge interval.',
 'In these steady comparison plots, $@bar p=p/p_@infty$; with the solver pressure convention, $@bar p=@gamma M_@infty^2p$. This factor is 315 for the stated Mach-15 case. The first and second derivatives of $@bar p$ are reconstructed from the archived pressure samples by degree-five least-squares fits to seven neighboring points in the shifted physical coordinate $x$, scaled locally for conditioning. One-sided neighbor sets are used at the endpoints. All four panels display $-1@le x@le1.5$, covering the tabulated comparison intervals. Blue denotes the wall and red the post-shock line in every panel.','R1.5/M07/M08')
change('The smooth profiles in Figures @ref{fig:para_dp} and @ref{fig:para_d2p}, including the large but continuous variation near the nose, therefore provide evidence that the computed base flow retains the differentiability required for the nonlinear unsteady calculation.',
 'Figures @ref{fig:para_dp} and @ref{fig:para_d2p} are postprocessing diagnostics of these archived pressure curves. Their local fits do not independently verify the discrete viscous operator or establish its global convergence order.','R1.M08/2')
change('$p$ & Wall & $[-0.931,', '$@bar p$ & Wall & $[-0.931,','R1.5')
change('$p$ & Post-shock & $[-0.922,', '$@bar p$ & Post-shock & $[-0.922,','R1.5')
old=next(line for line in text.splitlines() if T('@caption{Parabolic leading-edge steady-flow') in line)
new='  @caption{Parabolic-leading-edge comparison with @citet{Zhong01} over the complete tabulated interval: (a) $@bar p=p/p_@infty$, (b) spanwise vorticity, (c) $@mathrm d@bar p/@mathrm dx$, and (d) $@mathrm d^2@bar p/@mathrm dx^2$. The wall is blue and the post-shock line red in every panel. Curves are reprocessed from archived data; derivatives use the stated seven-point local fits.}'
change(old,new,'R1.M07/M08/5')
change('The present shock-fitting grid contains $30@times101@times40$ points, as shown together with the computed steady pressure field in Figure @ref{fig:cone_mesh}.',
 'Figure @ref{fig:cone_mesh} is redrawn from a recovered archive with $201@times151@times41$ saved nodes. Direct coordinate checks identify one polar ghost row and one periodic duplicate, leaving $200@times151@times40$ physical nodes. The $120@times151@times40$ input distributed with the baseline is a separate compact example, not this archived visualization. The source-field and curve records are distinguished in Section~@ref{sec:reproducibility}.','R1.2b/M09')
change('Blunt-cone benchmark at $1^@circ$ angle of attack: (a) shock-fitting computational grid and (b) steady wall-pressure distribution with velocity contours on the streamwise cross-section.',
 'Blunt-cone archive at $1^@circ$ angle of attack: (a) subsampled wall/shock grid lines and selected normal lines from the recovered grid; (b) wall pressure $p_w/p_@infty$ with its numerical color scale. The visualizations use the recovered field rather than an inferred scale for the earlier image.','R1.2b/M09')
change('The slightly larger leeward discrepancy is associated with the stronger pressure variation near the nose and along the downstream expansion.',
 'The lower axes of Figure @ref{fig:cone_pressure_compare} expose the signed discrepancies at the reference stations. These differences include reference digitization and interpolation; the figure alone does not identify their physical or discretization origin.','R1.9a')
old=next(line for line in text.splitlines() if 'caption{' in line and 'leeward' in line.lower() and 'windward' in line.lower())
change(old,'  @caption{Blunt-cone wall-pressure comparison: (a) leeward and (b) windward meridians. Upper axes compare the archived present curves with @citet{Li08}; lower axes show present-minus-reference values after linear interpolation to the reference stations. Differences include digitization and interpolation effects.}','R1.9a')
change('The ordinate $h$ is the nondimensional wall-normal distance.',
 'The ordinate $h$ is the nondimensional wall-normal distance, shown in units of $10^{-3}$.','R1.M10/M04')
change('Separate example grid; manuscript grid is $30@times101@times40$',
 'Separate example; recovered visualization has $200@times151@times40$ physical nodes','R1.2b')
marker='Each case includes SHA-256 checksums for its configuration and numerical files.'
change('@section{Reproducibility and Software Availability}',
       '@section{Reproducibility and Software Availability}'+chr(10)+'@label{sec:reproducibility}','R1.2b/reproducibility')
note=('The source-based figure revisions additionally provide their extracted curves, source-file hashes, and plotting scripts. The recovered cone field has 100 pieces and saved extents $201@times151@times41$; polar half-turn and periodic-duplicate coordinate checks have zero discrepancy. Its principal-meridian pressures differ from the separately archived one-dimensional exports by at most $3.95@times10^{-5}$ of the maximum pressure. They are therefore recorded as closely corresponding archive products, not certified identical iteration snapshots. The original production configuration for these exports has not been recovered. A separate parabolic perturbation field with $181@times241@times8$ nodes is not substituted for the reported $181@times161@times8$ response dataset.'+chr(10)+chr(10))
change(marker,note+marker,'R1.2b/M09/reproducibility')
key='Tewfik60';assert T('@bibitem') in text and ('{'+key+'}') not in before
bib=T('@bibitem[Tewfik and Giedt(1960)]{Tewfik60}')+chr(10)+'O. K. Tewfik, W. H. Giedt,'+chr(10)+'Heat transfer, recovery factor, and pressure distributions around a circular cylinder, normal to a supersonic rarefied-air stream,'+chr(10)+'Journal of the Aerospace Sciences 27 (10) (1960) 721--729.'+chr(10)+T('@url{https://doi.org/10.2514/8.8737}.')+chr(10)+chr(10)
change('@end{thebibliography}',bib+'@end{thebibliography}','R1.9b')
frozen=[p for p in before.split(chr(10)*2) if not p.lstrip().startswith('%') and any(k in p for k in ['687.018','666.666','691.057','714.286','sampling interval','sampling window','Fourier sampling','FFT','finite-window'])]
for p in frozen:assert p in text,'Frozen frequency/sampling paragraph changed'
start=before.index('The unsteady calculation applies a planar fast acoustic disturbance')
end=before.index(T('@section{Reproducibility and Software Availability}'),start)
assert before[start:end] in text,'Frozen HIFiRE forcing/history/spectral section changed'
assert '30'+chr(92)+'times101'+chr(92)+'times40' not in text
assert (D/'pointwise_figure_assets.json').exists()
baseline=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf-8')
marked,html,counts=render(baseline,text)
normal=lambda s:re.sub(r'\s+',' ',re.sub(chr(92)*2+r'par\b','',s)).strip()
assert normal(clean(marked))==normal(text)
(R/'cpc_new_CPCstyle_CPC_v4.tex').write_text(marked,encoding='utf-8')
(D/'manuscript_pointwise_clean.tex').write_text(text,encoding='utf-8')
(D/'逐字修订对照.html').write_text(html,encoding='utf-8')
(D/'pointwise_manuscript_changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=dict(tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),counts=counts,
 frozen_frequency_paragraphs=len(frozen),baseline_Figure_files_modified=False,paper_figure_references_changed=True,
 source_based_figure_replacements=9,new_production_flow_computations=False,numerical_solver_sources_changed=False,
 archived_errors_recomputed=True,extra_experimental_digitization_in_manuscript=False,
 current_PDF='output/pdf/manuscript_v4_pointwise_revision.pdf')
(D/'pointwise_manuscript_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
