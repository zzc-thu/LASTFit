from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1]
p=R/'revision/gcl_pdf_checks.json'
j=json.loads(p.read_text(encoding='utf-8'))
assert j['pdf_sha256']==hashlib.sha256((R/'output/pdf/manuscript_v4_gcl_revision.pdf').read_bytes()).hexdigest()
assert j['tex_sha256']==hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest()
j.update(visual_review_status='PASS',visual_review_notes=[
    'All 41 pages inspected in overview contact sheets; methodology, outlet, Taylor/geometry tables and appendices checked in detail.',
    'Follow-up render confirms newly added floats centered and duplicated appendix prefixes removed.',
    'No clipped formulas, overlapping text, missing references or blank pages observed; original figures retained.',
    'Two minor pre-existing overfull warnings (2.608 pt and 0.36884 pt) match the earlier text-revision log and have no off-page text.'
],reviewed_details=[8,10,17,18,38,39],reviewed_overview_pages=list(range(1,j['pages']+1)))
p.write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
print('Visual review recorded for current PDF and source hashes.')
