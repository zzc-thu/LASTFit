"""Deliver a matched manuscript PDF/LaTeX archive after visual QA."""
from pathlib import Path
import hashlib,json,zipfile
R=Path(__file__).resolve().parents[1]
qa=json.loads((R/'revision/gcl_pdf_checks.json').read_text(encoding='utf-8'))
assert qa['visual_review_status']=='PASS', 'Visual review required before delivery'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
assert qa['tex_sha256']==sha(R/'cpc_new_CPCstyle_CPC_v4.tex')
assert qa['pdf_sha256']==sha(R/'output/pdf/manuscript_v4_gcl_revision.pdf')
dest=R/'output/LASTFit_CPC_v4_GCL_LaTeX_Source.zip'
files=[R/'cpc_new_CPCstyle_CPC_v4.tex']+sorted(p for p in (R/'Figure').iterdir() if p.is_file())
files += [R/'revision'/s for s in ['论文同步修订说明_GCL.md','逐字修订对照.html','gcl_manuscript_changes.json','gcl_manuscript_manifest.json','gcl_pdf_checks.json','gcl_metrics_appendix.tex','gcl_verification_intro.tex','update_gcl_manuscript.py','prepare_gcl_manuscript.py']]
files += [R/'revision/history/pre_gcl_paper'/s for s in ['clean.tex','manifest.json']]
files += [R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex']
files += [R/'results/operator_taylor/acceptance_gcl_04/analysis.json',R/'results/operator_taylor/acceptance_gcl_04/taylor_orders.csv',R/'results/C02_repair/runs/acceptance_03/analysis.json']
files += sorted((R/'results/operator_taylor/acceptance_gcl_04').glob('*/equivalence.csv'))
readme='''CPC v4 GCL/operator manuscript revision, 2026-11-25

Compile from this archive root with XeLaTeX (TeX Live 2023 was verified):
  xelatex -interaction=nonstopmode -halt-on-error cpc_new_CPCstyle_CPC_v4.tex
Repeat until references are stable. This file includes the bibliography.
Requires elsarticle, fontspec, hyperref and the standard packages declared in the preamble.

Red additions/replacements compare against the supplied read-only v3 baseline.
Deleted material is retained with red strikeout in revision/逐字修订对照.html.
Original 23 figures are unchanged. Native operator/geometric evidence is new;
historical physical flow datasets have not been regenerated with the repair.
Frequency and historical sampling/post-processing remain frozen.

The numerical code is baseline dd59ee8e59a3 plus a separate repair patch,
distributed in code/LASTFit_dd59_GCL_FSP_repair_source.zip in the v4 workspace.
This manuscript archive is not a replacement for that numerical-code package.

Do not rerun the revision builder after manual manuscript edits: it rebuilds
from a frozen pre-GCL snapshot, included only for audit/reproducibility.
'''
partial=dest.with_suffix('.zip.partial')
with zipfile.ZipFile(partial,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files:z.write(p,p.relative_to(R).as_posix())
    z.writestr('README_GCL_REVISION.txt',readme)
    z.writestr('SHA256SUMS.json',json.dumps({p.relative_to(R).as_posix():sha(p) for p in files},ensure_ascii=False,indent=2))
with zipfile.ZipFile(partial) as z:
    assert z.testzip() is None
    for p in files: assert hashlib.sha256(z.read(p.relative_to(R).as_posix())).hexdigest()==sha(p)
partial.replace(dest)
delivery=dict(date='2026-11-25',status='Verified manuscript revision preview; production evidence still pending',tex='cpc_new_CPCstyle_CPC_v4.tex',pdf='output/pdf/manuscript_v4_gcl_revision.pdf',latex_archive=str(dest.relative_to(R)).replace('\\','/'),pages=qa['pages'],sha256={str(p.relative_to(R)).replace('\\','/'):sha(p) for p in [R/'cpc_new_CPCstyle_CPC_v4.tex',R/'output/pdf/manuscript_v4_gcl_revision.pdf',dest]},evidence={'Taylor_configurations':13,'Taylor_perturbations':520,'direction_region_checks':780,'curved_grid_cases':25,'Cartesian_controls':2,'first_order_controls':4,'CFL_entry_checks':4},frequency_changed=False,original_figures_changed=False,solver_sources_changed_this_step=False,production_flows_regenerated=False,implicit_production_convergence_verified=False,redline='Lexical against v3; deletions in companion HTML',visual_review=qa['visual_review_status'])
(R/'revision/gcl_paper_delivery.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2),encoding='utf-8')
previous=json.loads((R/'revision/delivery_manifest.json').read_text(encoding='utf-8'))
previous.update(tex_sha256=delivery['sha256'][delivery['tex']],pdf_sha256=delivery['sha256'][delivery['pdf']],pdf_pages=qa['pages'],current_manuscript_pdf=delivery['pdf'],current_latex_archive=delivery['latex_archive'],manuscript_method_and_native_verification_updated=True,manuscript_update_report='revision/论文同步修订说明_GCL.md',native_verification_in_manuscript=True,redline_status='PASS',pdf_layout_status='PASS',readiness=delivery['status'],paper_delivery_manifest='revision/gcl_paper_delivery.json')
(R/'revision/delivery_manifest.json').write_text(json.dumps(previous,ensure_ascii=False,indent=2),encoding='utf-8')
readme_path=R/'README.md';old=readme_path.read_text(encoding='utf-8')
backup=R/'revision/history/pre_gcl_paper/README.md'
if not backup.exists():backup.write_text(old,encoding='utf-8')
head='''> **当前论文入口（2026-11-25）**：[GCL修订红字PDF](output/pdf/manuscript_v4_gcl_revision.pdf)、[主LaTeX](cpc_new_CPCstyle_CPC_v4.tex)、[匹配的LaTeX源包](output/LASTFit_CPC_v4_GCL_LaTeX_Source.zip)。新增共享算子／GCL方法、原生Taylor及几何验证，已编译并逐页检查。详见[本轮论文同步说明](revision/论文同步修订说明_GCL.md)、[最新补算清单](revision/需要补充计算算例清单.md)及[交付校验](revision/gcl_paper_delivery.json)。
>
> 仍是返修工作稿：物理生产算例、隐式迭代收敛、幅相／反射／性能待补算。频率、采样后处理和23张旧图未改。旧`manuscript_v4_text_revision.pdf`及下方早期阶段说明保留作历史对照，不是当前PDF。

'''
if not old.startswith('> **当前论文入口'): readme_path.write_text(head+old,encoding='utf-8')
print(json.dumps(delivery,ensure_ascii=False,indent=2))
