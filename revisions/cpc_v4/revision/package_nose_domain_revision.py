"""Package, independently compile, then publish the bounded nose-data revision."""
from pathlib import Path
import sys,re,json,hashlib,shutil,subprocess,zipfile
R=Path(__file__).resolve().parents[1];D=R/'revision';T=R/'tmp/nose_domain_revision_20261126'
O=R/'output/Revision_20261126_Nose_Domain';Z=R/'output/LASTFit_CPC_v4_Nose_Domain_LaTeX_Source_20261126.zip'
MAIN='cpc_new_CPCstyle_CPC_v4.tex'
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def texts(p):
 with fitz.open(p) as doc:return [' '.join(x.get_text().split()) for x in doc]
README='''CPC v4 圆头段比较修订，2026-11-26。
主文件cpc_new_CPCstyle_CPC_v4.tex。在解压根目录以XeLaTeX连续编译三次；参考文献内置，无需BibTeX。需要TeX Live标准包、Times New Roman及中文回复使用的系统字体。
保留原文字为黑色，新增/替换词句为红色，删除记录见revision/逐字修订对照.html。
图8恢复原网格/云图及完整U/P色标。图9只用30×101×40圆头段原生场，s/r_n实际范围0.02514至1.48353；61个评价站位的定量比较限于0.05至1.45，未外推至直锥段。
找回场的原生产配置、完整收敛历史和源版本尚未恢复，不把旧场当成修复后求解器的新生产验收。图4(c)保持已选三组定性温度等值线及重建来源说明。
中文逐条回复含31项，18完整完成、11部分完成、2主要待算。11个待长算case未启动；其独立完整文件夹另在Long_Calculation_Cases/Required_20261126，Git返修分支同步提供。
旧频率、采样帧和FFT不变。本包仍为有明确待补结果的返修工作稿。
'''
def package():
 text=(R/MAIN).read_text(encoding='utf8');images=sorted(set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',text)))
 assert 'figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.pdf' in images
 assert 'figures_new/cone_review_preview/cone_original_restored_preview.pdf' in images
 paths=[MAIN]+images+['Figure/mesh_M6A1.png','Figure/Contour_M6A1.png','review/cpc_new_CPCstyle_CPC_v3_baseline.tex',
 'revision/responses_nose_domain_cn.tex','revision/responses_nose_domain_cn.json','revision/completed_responses_cn.tex','revision/completed_responses_cn.json','revision/reviewer_progress.tex','revision/reviewer_progress.json','revision/review_items.json',
 'revision/审稿意见逐条回复_中文修订稿.md','revision/已完成审稿意见逐条回复_中文.md','revision/逐字修订对照.html','revision/审稿意见完成进度_红字版.html','revision/审稿意见逐条任务表.csv','revision/nose_domain_manuscript_changes.json',
 'Long_Calculation_Cases/Required_20261126/README_先读.md','Long_Calculation_Cases/Required_20261126/case索引.csv']
 paths += [p.relative_to(R).as_posix() for p in (R/'results/five_degree_deep_search/recovered_nose5_30x101x40').rglob('*') if p.is_file()]
 entries={p:(R/p).read_bytes() for p in sorted(set(paths))};entries['README_编译与范围.txt']=README.encode('utf8')
 manifest={p:hashlib.sha256(b).hexdigest() for p,b in entries.items()}
 entries['SOURCE_MANIFEST.json']=json.dumps(dict(files=manifest,figures=images,solver_executed_this_round=False),ensure_ascii=False,indent=2).encode('utf8')
 with zipfile.ZipFile(Z,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for p,b in entries.items():z.writestr(p,b)
 stage=T/'source_check';stage.mkdir(exist_ok=True)
 with zipfile.ZipFile(Z) as z:assert z.testzip() is None;z.extractall(stage)
 for p,h in manifest.items():assert sha(stage/p)==h,p
 build=stage/'build';build.mkdir(exist_ok=True)
 for n in range(1,4):
  with (build/f'pass-{n}.txt').open('w',encoding='utf8') as f:
   run=subprocess.run(['F:/texlive/2023/bin/windows/xelatex.exe','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory=build','-jobname=source_check',MAIN],cwd=stage,stdout=f,stderr=subprocess.STDOUT)
  if run.returncode:raise RuntimeError((build/f'pass-{n}.txt').read_text(encoding='utf8',errors='replace')[-4000:])
  print('Standalone source package pass',n,'complete',flush=True)
 ref=T/'manuscript_v4_nose_domain_revision/manuscript_v4_nose_domain_revision.pdf'
 assert texts(ref)==texts(build/'source_check.pdf'),'Extracted build page text differs'
 log=(build/'source_check.log').read_text(encoding='utf8',errors='replace')
 for bad in ['Missing character:','There were undefined references','Float too large for page','Overfull \\vbox']:assert bad not in log,bad
 dump(D/'nose_domain_source_package_checks.json',dict(status='PASS',archive=Z.relative_to(R).as_posix(),sha256=sha(Z),tex_sha256=sha(R/MAIN),pages=len(texts(ref)),extracted_compile_passes=3,page_text_matches=True,referenced_figures=len(images),files=len(entries)))
 print('Standalone source package verification PASS',flush=True)
def publish():
 q=json.loads((D/'nose_domain_pdf_checks.json').read_text(encoding='utf8'));s=json.loads((D/'nose_domain_source_package_checks.json').read_text(encoding='utf8'))
 jobs=['manuscript_v4_nose_domain_revision','responses_nose_domain_cn','completed_responses_cn','reviewer_progress']
 for j in jobs:assert q[j]['visual_review_status']=='PASS';assert sha(R/q[j]['pdf'])==q[j]['sha256']
 assert s['status']=='PASS' and sha(Z)==s['sha256'] and sha(R/MAIN)==s['tex_sha256']==q['manuscript_tex_sha256']
 O.mkdir(exist_ok=True);backup=D/'history/pre_nose_domain_paper_20261126/published_files';backup.mkdir(exist_ok=True)
 targets={jobs[0]:('manuscript_v4_nose_domain_revision.pdf','01_修正论文_词句标红.pdf'),jobs[1]:('审稿意见逐条回复_中文修订稿.pdf','02_审稿意见逐条回复_中文.pdf'),jobs[2]:('已完成审稿意见逐条回复_中文.pdf','06_已完成18项逐条回复.pdf'),jobs[3]:('审稿意见完成进度_红字版.pdf','03_审稿意见完成进度_红字版.pdf')}
 for job,(name,delivery) in targets.items():
  dest=R/'output/pdf'/name
  if dest.exists() and not (backup/name).exists():shutil.copy2(dest,backup/name)
  shutil.copy2(R/q[job]['pdf'],dest);shutil.copy2(dest,O/delivery)
 for src,dest in [(Z,Z.name),(D/'审稿意见逐条回复_中文修订稿.md','02_审稿意见逐条回复_中文_可编辑.md'),(D/'逐字修订对照.html','05_逐字修订对照.html'),(R/'figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.png','07_图9_圆头段比较.png')]:shutil.copy2(src,O/dest)
 replies=json.loads((D/'responses_nose_domain_cn.json').read_text(encoding='utf8'))
 pending=['未完成事项：18完整完成、11部分完成、2主要待补算。','']
 for v in replies['records']:
  if v['state']!='complete':pending += [v['ID']+'：'+v['title']]+['- '+x for x in v['remaining']]+['']
 pending += ['11个必要长算case，均未启动：',(R/'Long_Calculation_Cases/Required_20261126/case索引.csv').read_text(encoding='utf-8-sig')]
 (O/'04_待补事项与11个长算case.txt').write_text('\n'.join(pending),encoding='utf8');(O/'README_先读.txt').write_text(README,encoding='utf8')
 files={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in O.iterdir() if p.is_file() and p.name!='DELIVERY_MANIFEST.json'}
 m=dict(date='2026-11-26',folder=O.relative_to(R).as_posix(),manuscript='output/pdf/manuscript_v4_nose_domain_revision.pdf',manuscript_tex=MAIN,tex_sha256=sha(R/MAIN),pdf_sha256=q[jobs[0]]['sha256'],pages=q[jobs[0]]['pages'],replies='output/pdf/审稿意见逐条回复_中文修订稿.pdf',progress='output/pdf/审稿意见完成进度_红字版.pdf',latex_archive=Z.relative_to(R).as_posix(),latex_archive_sha256=sha(Z),review_counts=replies['review_counts'],original_quotes_sha256=replies['original_quotes_sha256'],figure8_retained_original=True,figure9='figures_new/five_degree_deep_search/recovered_nose5_vs_Li2008.pdf',figure9_page=29,table11_page=28,nose_wall_domain=[.02514457380268607,1.4835298475449148],comparison_metric_domain=[.05,1.45],readiness='working_revision_with_pending_results',long_case_pack='Long_Calculation_Cases/Required_20261126',prepared_cases=11,solver_executed_this_round=False,production_runs_launched=False,frequency_frames_fft_modified=False,files=files,qa=['revision/nose_domain_pdf_checks.json','revision/nose_domain_source_package_checks.json'])
 dump(O/'DELIVERY_MANIFEST.json',m);dump(D/'current_delivery.json',m)
 old=json.loads((D/'delivery_manifest.json').read_text(encoding='utf8'));old.update(current_manuscript_pdf=m['manuscript'],tex_sha256=m['tex_sha256'],pdf_sha256=m['pdf_sha256'],pdf_pages=m['pages'],current_latex_archive=m['latex_archive'],paper_delivery_manifest='revision/current_delivery.json',reviewer_progress_counts=m['review_counts'],readiness=m['readiness'],long_production_runs_launched=False);dump(D/'delivery_manifest.json',old)
 for name in ['cone_figure_current_preview.json','temperature_figure_current_preview.json']:
  p=D/name
  if p.exists():
   v=json.loads(p.read_text(encoding='utf8'));v['manuscript']=m['manuscript']
   if name.startswith('cone'):v.update(second_figure_paper_replaced=True,second_figure= m['figure9'],second_figure_page=29)
   dump(p,v)
 note='\n\n2026-11-26最新入口：`output/Revision_20261126_Nose_Domain`，`revision/current_delivery.json`。图8保持原图，图9只用30×101×40圆头段实际范围；61点误差评价限0.05≤s/r_n≤1.45。红字论文、31项中文回复、18项完成子集、进度及独立编译通过的源包同步。状态18完成/11部分/2主要待算；11个case未启动；原生产Config及完整历史仍待核实；历史频率/帧/FFT不变。Git同步分支`revision/cpc-v4-nose-20261126`，基于dd59，src为已验收隐式/时间/GCL修复加两项构建兼容修改，Linux原生尚未验收。\n'
 for name in ['AGENTS.md','README.md']:
  p=R/name;text=p.read_text(encoding='utf8')
  if name=='README.md':text=text.split('\n',1)[0]+note+'\n'+text.split('\n',1)[1]
  else:text+=note
  p.write_text(text,encoding='utf8')
 print(json.dumps(dict(folder=str(O),pages=m['pages'],source_package_verified=True,review_counts=m['review_counts']),ensure_ascii=False))
if __name__=='__main__':globals()[sys.argv[1]]()
