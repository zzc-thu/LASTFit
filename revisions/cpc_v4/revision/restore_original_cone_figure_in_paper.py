"""Restore the approved original cone images; keep unresolved comparison explicit."""
from pathlib import Path
import sys,re,json,hashlib,shutil,subprocess
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from prepare_gcl_manuscript import clean,argument
from prepare_approved_figure_manuscript import marked_words,figure,revision_html
H=R/'revision/history/pre_cone_original_restoration_20261126'
T=R/'tmp/cone_original_restoration_20261126';T.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=R/'cpc_new_CPCstyle_CPC_v4.tex'
 assert not (R/'revision/cone_original_restoration_changes.json').exists(),'Already applied'
 H.mkdir(exist_ok=True)
 for name in ['cpc_new_CPCstyle_CPC_v4.tex','revision/逐字修订对照.html','revision/current_delivery.json']:
  q=H/Path(name).name;shutil.copy2(R/name,q)
 before=p.read_text(encoding='utf8');src=clean(before)
 base=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf8')
 old_fig=figure(before,'fig:cone_mesh');original_fig=figure(base,'fig:cone_mesh')[0]
 cap0=re.search(r'\\caption\{',original_fig);cap0,_=argument(original_fig,cap0.end()-1)
 caption=r'Blunt-cone benchmark at $1^\circ$ angle of attack: (a) the original shock-fitting computational grid and (b) the original steady wall-pressure distribution with velocity contours on the streamwise cross-section. The original numerical scales labeled $U$ and $P$ are retained. These images provide qualitative flow-field context; geometry matching for the historical pressure comparison remains pending.'
 new_fig=r'''\begin{figure}[htbp]
  \centering
  \includegraphics[width=\textwidth]{figures_new/cone_review_preview/cone_original_restored_preview.pdf}
  \caption{'''+marked_words(cap0,caption)+r'''}
  \label{fig:cone_mesh}
\end{figure}'''
 before=before[:old_fig.start()]+new_fig+before[old_fig.end():]
 # Replace only the opening provenance sentences, preserving the grid audit.
 start=before.index(r'\rev{Figure} \rev{\ref{fig:cone_mesh}}')
 end=before.index(' The wall pressure is sampled',start)
 text=r'''The original grid and steady-field images are retained in Figure~\ref{fig:cone_mesh}. A separately recovered archive contains $201\times151\times41$ saved nodes. Coordinate checks identify one polar ghost row and one periodic duplicate, leaving $200\times151\times40$ physical nodes. Its straight cone section has a measured half-angle of $7^\circ$, whereas the reference configuration of \citet{Li08} has a half-angle of $5^\circ$. The $120\times151\times40$ baseline input is a separate compact example. These sources cannot be treated as an already verified common configuration. The original images are retained for qualitative context, while the pressure comparison below remains provisional until a matching five-degree result is recovered. Its reported percentage differences are descriptive curve differences, not validated same-geometry solver errors. The field and curve records are distinguished in Section~\ref{sec:reproducibility}.'''
 base_start=base.index('The present shock-fitting grid contains')
 base_end=base.index(' The wall pressure is sampled',base_start)
 before=before[:start]+marked_words(base[base_start:base_end],text)+before[end:]
 old='confirming close agreement with the reference wall-pressure distributions.'
 assert before.count(old)==1
 before=before.replace(old,r'\rev{describing} \rev{the} \rev{historical} \rev{curve} \rev{differences} \rev{without} \rev{establishing} \rev{matched-geometry} \rev{validation}.')
 p.write_text(before,encoding='utf8')
 (R/'revision/逐字修订对照.html').write_text(revision_html(base,clean(before)),encoding='utf8')
 changes=dict(manuscript_tex_sha256=sha(p),previous_tex_sha256=sha(H/p.name),
  restored_figure='figures_new/cone_review_preview/cone_original_restored_preview.pdf',
  restored_figure_sha256=sha(R/'figures_new/cone_review_preview/cone_original_restored_preview.pdf'),
  original_images_sha256={str(q.relative_to(R)):sha(q) for q in [R/'Figure/mesh_M6A1.png',R/'Figure/Contour_M6A1.png']},
  scope='Restore Figure 8 original images with complete colour bars; qualify unresolved Figure 9 geometry correspondence.',
  second_figure_replaced=False,solver_modified=False,production_runs_launched=False,redline='Word-level against v3; other edits preserved')
 (R/'revision/cone_original_restoration_changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2),encoding='utf8')
 job='manuscript_v4_original_cone_restored'
 for n in range(1,4):
  log=T/f'pass-{n}.txt'
  with log.open('w',encoding='utf8') as f:
   done=subprocess.run(['F:/texlive/2023/bin/windows/xelatex.exe','-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder','-jobname='+job,'-output-directory='+str(T),str(p)],cwd=R,stdout=f,stderr=subprocess.STDOUT)
  if done.returncode:raise RuntimeError(log.read_text(encoding='utf8',errors='replace')[-4000:])
  print('Original cone figure manuscript pass',n,'complete',flush=True)
 assert sha(p)==changes['manuscript_tex_sha256']
 print(T/(job+'.pdf'),flush=True)
if __name__=='__main__':main()
