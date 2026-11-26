"""Attach the latest planning clarification; leave the validated paper bytes frozen."""
from pathlib import Path
import json,hashlib,shutil,zipfile
R=Path(__file__).resolve().parents[1];D=R/'revision';O=R/'output/Revision_20261126_Nose_Domain'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 plan=dict(date='2026-11-26',status='recommended_consolidation_not_ready_to_launch',core_cases=7,hifire_steady_grids=3,hifire_NS_amplitudes=[.0005,.00025,.000125],hifire_LNS_reference=.0005,supersedes_default_runs=['A01-A03 cylinder','B01-B05 parabola','C01-C03 angled cone'],prepared_11_folders_retained='Long_Calculation_Cases/Required_20261126',prepared_HIFiRE_7_case_bundle=False,production_runs_launched=False,remaining_specific_review_issues=['old parabola two-station and 3.90 percent provenance or replacement','historical HIFiRE E2 E3 E4 harmonic evidence'],frequency_frames_fft_modified=False,report='revision/LNS_HIFiRE可行性与当前待补计算_20261126.md')
 dump(D/'hifire_consolidated_long_plan.json',plan)
 report=D/'LNS_HIFiRE可行性与当前待补计算_20261126.md';shutil.copy2(report,O/'08_LNS与HIFiRE统一补算建议.md')
 note='最新补算建议：三网格及三幅值/三维极轴验证集中到HIFiRE，共7个核心case；旧11目录为历史准备材料。新7组输入尚须匹配与验收，未启动。论文及逐条回复仍是已有结果的快照，新HIFiRE计划不计已完成。详见08。\n\n'
 p=O/'README_先读.txt';p.write_text(note+p.read_text(encoding='utf8'),encoding='utf8')
 p=O/'04_待补事项与11个长算case.txt';old=p.read_text(encoding='utf8');p.write_text(note+'下列是论文快照对应的未完成项和历史11目录，不是最新必须全部运行的清单。\n\n'+old,encoding='utf8')
 m=json.loads((D/'current_delivery.json').read_text(encoding='utf8'));z=R/m['latex_archive']
 hist=D/'history/pre_nose_domain_paper_20261126'/z.name
 if not hist.exists():shutil.copy2(z,hist)
 with zipfile.ZipFile(z) as source:entries={n:source.read(n) for n in source.namelist()}
 sm=json.loads(entries['SOURCE_MANIFEST.json'])
 for rel in ['revision/LNS_HIFiRE可行性与当前待补计算_20261126.md','revision/hifire_consolidated_long_plan.json','revision/长时间计算任务清单.md']:
  b=(R/rel).read_bytes();entries[rel]=b;sm['files'][rel]=hashlib.sha256(b).hexdigest()
 entries['README_编译与范围.txt']=note.encode('utf8')+entries['README_编译与范围.txt'];sm['files']['README_编译与范围.txt']=hashlib.sha256(entries['README_编译与范围.txt']).hexdigest()
 entries['SOURCE_MANIFEST.json']=json.dumps(sm,ensure_ascii=False,indent=2).encode('utf8')
 tmp=z.with_suffix('.zip.updated')
 with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as target:
  for n,b in entries.items():target.writestr(n,b)
 tmp.replace(z)
 with zipfile.ZipFile(z) as target:
  assert target.testzip() is None
  for n,h in sm['files'].items():assert hashlib.sha256(target.read(n)).hexdigest()==h,n
  assert target.read('cpc_new_CPCstyle_CPC_v4.tex')==(R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()
 shutil.copy2(z,O/z.name)
 checks=D/'nose_domain_source_package_checks.json';q=json.loads(checks.read_text(encoding='utf8'));q.update(sha256=sha(z),files=len(entries),planning_only_addendum=True,compiled_TeX_and_figures_unchanged=True);dump(checks,q)
 m.update(latex_archive_sha256=sha(z),planning_note=plan['report'],recommended_core_cases=7,prepared_cases_status='11 historical folders retained; revised seven-case HIFiRE design not yet frozen')
 m['files']={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in O.iterdir() if p.is_file() and p.name!='DELIVERY_MANIFEST.json'}
 dump(D/'current_delivery.json',m);dump(O/'DELIVERY_MANIFEST.json',m)
 p=D/'delivery_manifest.json';q=json.loads(p.read_text(encoding='utf8'));q.update(planning_note=plan['report'],recommended_core_cases=7);dump(p,q)
 for name in ['README.md','AGENTS.md']:
  p=R/name;s=p.read_text(encoding='utf8');s+='\n\n2026-11-26后续问题的最新合并建议：网格收敛、三幅值和三维极轴响应集中HIFiRE，7个核心case；旧A/B/C共11目录保留为历史准备，不默认启动。见`revision/LNS_HIFiRE可行性与当前待补计算_20261126.md`。新网格与输入待冻结，尚无新增结果，不改历史频率/帧/FFT。\n';p.write_text(s,encoding='utf8')
 print('Plan addendum attached; validated manuscript and figure bytes unchanged.')
if __name__=='__main__':main()
