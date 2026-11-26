"""Publish matched, visually inspected v4 working manuscript and source archive."""
from pathlib import Path
import hashlib,json,zipfile
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
qa=json.loads((R/'revision/implicit_pdf_checks.json').read_text(encoding='utf-8'))
assert qa['visual_review_status']=='PASS'
tex=R/'cpc_new_CPCstyle_CPC_v4.tex';pdf=R/'output/pdf/manuscript_v4_implicit_revision.pdf'
assert qa['tex_sha256']==sha(tex) and qa['pdf_sha256']==sha(pdf)
code=json.loads((R/'code/LASTFit_implicit_repair/source_package.json').read_text(encoding='utf-8'))
assert sha(R/code['path'])==code['sha256']
dest=R/'output/LASTFit_CPC_v4_Implicit_LaTeX_Source.zip'
files=[tex]+sorted(p for p in (R/'Figure').iterdir() if p.is_file())
names=['逐字修订对照.html','implicit_manuscript_changes.json','implicit_manuscript_manifest.json','implicit_pdf_checks.json',
 'implicit_verification_text.tex','update_implicit_manuscript.py','prepare_gcl_manuscript.py','render_lexical_revision.py',
 '隐式路线修复与生产准备报告.md','LNS时间推进修复与短验证.md','长时间计算任务清单.md','需要补充计算算例清单.md',
 'final_text_audit.json','parabola_dimensional_reconstruction.json','审稿意见逐条对照.md','审稿意见逐条任务表.csv','review_items.json']
files += [R/'revision'/n for n in names]
files += [R/'revision/history/pre_implicit_paper/manuscript_gcl_clean.tex',R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex']
for folder in ['implicit_native/acceptance_01','operator_taylor/acceptance_implicit_01','production_preflight/coarse_03',
               'temporal_native/acceptance_time_01','operator_taylor/acceptance_time_spot_01']:
    for name in ['analysis.json','summary.csv','taylor_orders.csv']:
        p=R/'results'/folder/name
        if p.exists():files.append(p)
readme='''CPC v4 working revision, 2026-11-25

Compile cpc_new_CPCstyle_CPC_v4.tex with XeLaTeX until references stabilize.
TeX Live 2023 was checked. The bibliography is embedded; figures are included.
Red additions/replacements are lexical relative to the supplied v3 baseline;
deletions are retained as red strikeout in revision/逐字修订对照.html.

New evidence: native shared-operator/GCL, implicit-action, zero-step physical
grid and temporal-algorithm verification. The previous 23 scientific figures
are unchanged; no revised production flow solutions are claimed.
The RK4/AB4 oscillator is an algorithmic check, not CFD temporal convergence.
The code derives from exact dd59ee8e59a3 plus the supplied separate repair.
Code package: code/LASTFit_dd59_implicit_repair_source.zip in the v4 workspace.
This LaTeX archive is not that numerical code package.

Long computations and data/environment gaps are in revision/长时间计算任务清单.md.
Prescribed frequency, historical sampling and post-processing remain frozen.
This is a verified revision working draft, not a claim all referee evidence
has been completed. Do not rerun manuscript builders over later manual edits.
'''
partial=dest.with_suffix('.zip.partial')
with zipfile.ZipFile(partial,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files:z.write(p,p.relative_to(R).as_posix())
    z.writestr('README_IMPLICIT_REVISION.txt',readme)
    z.writestr('SHA256SUMS.json',json.dumps({p.relative_to(R).as_posix():sha(p) for p in files},ensure_ascii=False,indent=2))
with zipfile.ZipFile(partial) as z:
    assert z.testzip() is None
    for p in files:assert hashlib.sha256(z.read(p.relative_to(R).as_posix())).hexdigest()==sha(p)
partial.replace(dest)
delivery=dict(date='2026-11-25',status='Verified revision working draft; long production runs and data gaps pending',
 tex=tex.relative_to(R).as_posix(),pdf=pdf.relative_to(R).as_posix(),latex_archive=dest.relative_to(R).as_posix(),
 pages=qa['pages'],code_source_package=code,sha256={p.relative_to(R).as_posix():sha(p) for p in [tex,pdf,dest]},
 evidence=dict(implicit_configurations=13,complete_Taylor_configurations=13,complete_Taylor_checks=780,
  real_grid_initializations=8,real_grid_MPI_field_comparisons=68,temporal_configurations=4,current_build_Taylor_spot_configurations=2,current_build_Taylor_spot_checks=120),
 frequency_changed=False,original_figures_changed=False,production_flows_regenerated=False,
 redline='Lexical against v3; deletions in companion HTML',visual_review='PASS',long_run_list='revision/长时间计算任务清单.md')
(R/'revision/implicit_paper_delivery.json').write_text(json.dumps(delivery,ensure_ascii=False,indent=2),encoding='utf-8')
p=R/'revision/delivery_manifest.json';old=json.loads(p.read_text(encoding='utf-8'))
old.update(current_manuscript_pdf=delivery['pdf'],current_latex_archive=delivery['latex_archive'],
 tex_sha256=sha(tex),pdf_sha256=sha(pdf),pdf_pages=qa['pages'],current_code_source_package=code,
 manuscript_update_report='revision/隐式路线修复与生产准备报告.md',temporal_update_report='revision/LNS时间推进修复与短验证.md',
 paper_delivery_manifest='revision/implicit_paper_delivery.json',redline_status='PASS',pdf_layout_status='PASS',readiness=delivery['status'])
old.update(solver_repair_manifest='code/LASTFit_implicit_repair/repair_manifest.json',
 solver_test_report='revision/隐式路线修复与生产准备报告.md',
 solver_native_suite='results/operator_taylor/acceptance_implicit_01',
 solver_working_copy_status='PASS for short operator/GCL/implicit/time contracts; production convergence and response pending',
 solver_execution_scope='Native shared operator/GCL, implicit actions, 8 physical zero-step grids, 4 temporal contracts and 2 current-build Taylor spot cases; no converged production flow',
 implicit_and_temporal_evidence=delivery['evidence'])
p.write_text(json.dumps(old,ensure_ascii=False,indent=2),encoding='utf-8')
p=R/'README.md';old=p.read_text(encoding='utf-8').replace('> **当前论文入口','> **历史论文入口')
head='''> **当前论文入口（2026-11-25）**：[红字PDF](output/pdf/manuscript_v4_implicit_revision.pdf)、[主LaTeX](cpc_new_CPCstyle_CPC_v4.tex)、[匹配LaTeX源包](output/LASTFit_CPC_v4_Implicit_LaTeX_Source.zip)。已完成可在本机验证的代码／文字／短测试工作；[长计算及缺项清单](revision/长时间计算任务清单.md)列出后续依赖和验收量。
>
> 当前代码：[LASTFit_implicit_repair](code/LASTFit_implicit_repair/README_REPAIR.md)，[源码包](code/LASTFit_dd59_implicit_repair_source.zip)。新增隐式路线、真实网格初始化、RK4起步／AB4强迫和激波位移修复，详见[代码与生产准备报告](revision/隐式路线修复与生产准备报告.md)、[时间推进报告](revision/LNS时间推进修复与短验证.md)。这是返修工作稿：生产物理响应尚未重新计算；频率、采样、后处理和23张原图不变。下方旧入口保留作历史对照。

'''
p.write_text(head+old,encoding='utf-8')
print(json.dumps({k:v for k,v in delivery.items() if k!='sha256'},ensure_ascii=False,indent=2))
