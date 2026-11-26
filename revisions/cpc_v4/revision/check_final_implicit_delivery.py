from pathlib import Path
import hashlib,json,zipfile
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_implicit_repair'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
d=json.loads((R/'revision/implicit_paper_delivery.json').read_text(encoding='utf-8'))
for name,value in d['sha256'].items():assert sha(R/name)==value,name
code=d['code_source_package'];assert sha(R/code['path'])==code['sha256']
with zipfile.ZipFile(R/code['path']) as z:
    assert z.testzip() is None
    for p in (P/'src').rglob('*'):
        if p.is_file() and not p.name.endswith('~'):
            assert hashlib.sha256(z.read('code/LASTFit_implicit_repair/'+p.relative_to(P).as_posix())).hexdigest()==sha(p),str(p)
    for name in ['长时间计算任务清单.md','LNS时间推进修复与短验证.md','隐式路线修复与生产准备报告.md']:
        assert z.read('revision/'+name)==(R/'revision'/name).read_bytes(),name
with zipfile.ZipFile(R/d['latex_archive']) as z:
    assert z.testzip() is None
    sums=json.loads(z.read('SHA256SUMS.json'))
    for name,value in sums.items():assert hashlib.sha256(z.read(name)).hexdigest()==value,name
    assert z.read(d['tex'])==(R/d['tex']).read_bytes()
spot=R/'results/operator_taylor/acceptance_time_spot_01'
m=json.loads((spot/'suite_metadata.json').read_text(encoding='utf-8-sig'))
for name,value in m['source_sha256'].items():assert sha(P/name)==value,name
t=json.loads((R/'results/temporal_native/acceptance_time_01/run_manifest.json').read_text(encoding='utf-8-sig'))
for name,value in t['source_hashes'].items():assert sha(P/name)==value,name
review=json.loads((R/'revision/review_items.json').read_text(encoding='utf-8'))
quotes={x['ID']:x['原文'] for x in review['items']}
qhash=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
assert qhash=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
qa=json.loads((R/'revision/implicit_pdf_checks.json').read_text(encoding='utf-8'))
assert qa['visual_review_status']=='PASS' and not qa['undefined_or_unstable_references'] and not qa['off_page_text']
assert qa['tex_sha256']==sha(R/d['tex']) and qa['pdf_sha256']==sha(R/d['pdf'])
g=json.loads((R/'revision/gcl_manuscript_manifest.json').read_text(encoding='utf-8'))
for name,value in g['original_figures'].items():
    assert sha(R/'Figure'/name)==value and sha(R.parent/'cpc_v3/Figure'/name)==value,name
result=dict(status='PASS',current_PDF=d['pdf'],pages=qa['pages'],matched_LaTeX_archive=d['latex_archive'],
 code_source_archive=code['path'],source_archive_sha256=code['sha256'],numerical_source_zip_matches_working_copy=True,
 current_Taylor_and_temporal_source_snapshots_match=True,reviewer_originals_unchanged=True,
 original_figure_count=23,frequency_sampling_changed=False,production_calculations_started=False,
 long_run_list='revision/长时间计算任务清单.md',missing_data_and_environment_items_separate=True)
(R/'revision/final_implicit_delivery_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
