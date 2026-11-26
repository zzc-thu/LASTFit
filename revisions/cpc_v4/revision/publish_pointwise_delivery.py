from pathlib import Path
import hashlib,json,zipfile,shutil,sys
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=json.loads((R/'revision/pointwise_pdf_checks.json').read_text(encoding='utf-8'))
tex=R/'cpc_new_CPCstyle_CPC_v4.tex';pdf=R/'output/pdf/manuscript_v4_pointwise_revision.pdf'
assert checks['visual_review_status']=='PASS' and sha(tex)==checks['tex_sha256'] and sha(pdf)==checks['pdf_sha256']
clean=(R/'revision/manuscript_pointwise_clean.tex').read_text(encoding='utf-8')
assert '5.262' not in clean and '5.26\\%' not in clean
zipname=R/'output/LASTFit_CPC_v4_Pointwise_LaTeX_Source.zip'
assert not zipname.exists(),'Preserve a published package; do not overwrite it silently'
paths=[tex,R/'revision/manuscript_pointwise_clean.tex',R/'revision/逐字修订对照.html',R/'revision/pointwise_manuscript_manifest.json']
paths+=list((R/'Figure').glob('*'))
paths+=[p for p in (R/'figures_new').rglob('*') if p.is_file() and p.suffix.lower() in ['.pdf','.png']]
paths+=[p for p in (R/'inputs/pointwise_sources').rglob('*') if p.is_file() and p.suffix.lower() in ['.dat','.csv','.json','.npz','.py']]
paths+=[R/'revision'/n for n in ['pointwise_plot_style.py','plot_pointwise_figures.py','plot_pointwise_provenance_figures.py','analyze_pointwise_curves.py','pointwise_figure_contract.json','pointwise_figure_assets.json']]
readme='''This is the matched redline LaTeX working revision, not a completed resubmission.
Compile cpc_new_CPCstyle_CPC_v4.tex with XeLaTeX twice using TeX Live 2023 or compatible.
The manuscript uses elsarticle (installed TeX Live class), fontspec and Times New Roman.
All referenced original/new figure paths are preserved. References are embedded in the tex.
Original text kept by lexical comparison is black; additions/replacements red.
Deleted text appears as red strikeout in revision/逐字修订对照.html.
Scientific figures are source-based reprocessing, not new production flow solutions.
Historical forcing frequency, archived frames and FFT processing have not changed.
The raw data/style are included for provenance. Replotting scripts retain the source-workspace
Python package lookup; adjust only that library path on another machine before replotting.
No completed production convergence, physical NS/LNS or performance claim is implied.
'''
with zipfile.ZipFile(zipname,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(set(paths)):
        if p.is_file():z.write(p,p.relative_to(R).as_posix())
    z.writestr('README_SOURCE.txt',readme)
with zipfile.ZipFile(zipname) as z:
    assert z.read(tex.name)==tex.read_bytes()
    assert all(z.read(p.relative_to(R).as_posix())==p.read_bytes() for p in paths if p.is_file())
manifest=dict(current_tex=str(tex.relative_to(R)),tex_sha256=sha(tex),pdf=str(pdf.relative_to(R)),pdf_sha256=sha(pdf),pages=checks['pages'],
 latex_archive=str(zipname.relative_to(R)),latex_archive_sha256=sha(zipname),source_based_figure_replacements=9,
 visual_review_status='PASS',redline='Lexical; deletions retained in HTML',original_cylinder_figure_and_error_table_restored=True,
 production_runs_launched=False,frequency_sampling_postprocessing_changed=False)
(R/'revision/pointwise_paper_delivery.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
p=R/'revision/delivery_manifest.json';old=json.loads(p.read_text(encoding='utf-8'))
old.update(tex_sha256=sha(tex),pdf_sha256=sha(pdf),pdf_pages=checks['pages'],scientific_images_changed=True,
 current_manuscript_pdf=manifest['pdf'],current_latex_archive=manifest['latex_archive'],paper_delivery_manifest='revision/pointwise_paper_delivery.json',
 frequency_policy='Original inputs, archived frames and FFT frozen; new source-based comparison/profile figures only.',
 readiness='Revision working draft: 18 of 31 full comments completed; long physical runs, remaining data and Linux target verification pending')
p.write_text(json.dumps(old,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
