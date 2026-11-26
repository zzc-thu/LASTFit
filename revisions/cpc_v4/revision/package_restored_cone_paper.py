"""Deliver the restored image manuscript and a matching self-contained source ZIP."""
from pathlib import Path
import sys,re,json,hashlib,shutil,zipfile,subprocess
R=Path(__file__).resolve().parents[1]
T=R/'tmp/cone_original_restoration_20261126'
O=R/'output/Revision_20261126_Original_Cone_Restored'
Z=R/'output/LASTFit_CPC_v4_Original_Cone_Restored_LaTeX_Source_20261126.zip'
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def texts(p):
 with fitz.open(p) as d:return [' '.join(x.get_text().split()) for x in d]
def package():
 p=R/'cpc_new_CPCstyle_CPC_v4.tex';text=p.read_text(encoding='utf8')
 figure_paths=sorted(set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',text)))
 assert 'figures_new/cone_review_preview/cone_original_restored_preview.pdf' in figure_paths
 assert 'figures_new/pointwise/cone_grid.pdf' not in figure_paths
 paths=['cpc_new_CPCstyle_CPC_v4.tex']+figure_paths+[
  'Figure/mesh_M6A1.png','Figure/Contour_M6A1.png','revision/逐字修订对照.html',
  'revision/cone_original_restoration_changes.json','results/cone_reference_correspondence/audit.json',
  'results/five_degree_cone_search/搜索结论_中文.md']
 paths=sorted(set(paths))
 entries={x:(R/x).read_bytes() for x in paths}
 readme='''CPC v4：原钝锥图恢复稿，2026-11-26。
主文件：cpc_new_CPCstyle_CPC_v4.tex。
在解压后的根目录用XeLaTeX连续编译三次。需要elsarticle、fontspec、subfigure等TeX Live标准包及Times New Roman；参考文献内置，无需BibTeX。
图8使用作者确认的原网格/云图，保留完整U和P数值色标。两张原始图片一并附带，科学图像像素未更改。
新增/替换词句继续标红，删除记录见revision/逐字修订对照.html。
图9本轮未替换：旧7度归档场与Li文献5度几何不一致，正文标明其比较仍待核实。
已从本机和Git找到实际5度的代表性场，但尚无匹配稳态收敛记录，不能直接作为已验收稳态验证数据；搜索结论见results/five_degree_cone_search/搜索结论_中文.md。
本包是返修工作稿，尚非完成所有审稿要求的提交终稿。本轮没有运行求解器或长算，没有改动历史频率、采样帧和FFT。
上一轮逐条回复PDF及进度为历史快照；R1.9a已因几何对应问题重新列为待完成。该LaTeX包不混入旧版回复作为当前结论。
'''
 entries['README_编译与范围.txt']=readme.encode('utf8')
 manifest={x:hashlib.sha256(b).hexdigest() for x,b in entries.items()}
 entries['SOURCE_MANIFEST.json']=json.dumps(dict(files=manifest,figures=figure_paths,solver_executed=False),ensure_ascii=False,indent=2).encode('utf8')
 with zipfile.ZipFile(Z,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for x,b in entries.items():z.writestr(x,b)
 stage=T/'source_check';stage.mkdir(exist_ok=True)
 with zipfile.ZipFile(Z) as z:
  assert z.testzip() is None;z.extractall(stage)
 for name,expected in manifest.items():assert sha(stage/name)==expected
 b=stage/'build';b.mkdir(exist_ok=True)
 for n in range(1,4):
  with (b/f'pass-{n}.txt').open('w',encoding='utf8') as f:
   done=subprocess.run(['F:/texlive/2023/bin/windows/xelatex.exe','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory=build','-jobname=source_check','cpc_new_CPCstyle_CPC_v4.tex'],cwd=stage,stdout=f,stderr=subprocess.STDOUT)
  if done.returncode:raise RuntimeError((b/f'pass-{n}.txt').read_text(encoding='utf8',errors='replace')[-4000:])
  print('Restored original figure source package pass',n,'complete',flush=True)
 original=T/'manuscript_v4_original_cone_restored.pdf'
 assert texts(original)==texts(b/'source_check.pdf')
 final_log=(b/'source_check.log').read_text(encoding='utf8',errors='replace')
 for bad in ['Missing character:','undefined on input line','There were undefined references','Float too large for page','Overfull \\vbox']:assert bad not in final_log,bad
 dump(R/'revision/cone_original_source_package_checks.json',dict(status='PASS',archive=Z.relative_to(R).as_posix(),sha256=sha(Z),tex_sha256=sha(p),pages=len(texts(original)),extracted_compile_passes=3,page_text_matches=True,referenced_figures=len(figure_paths)))
 print('Source package standalone verification PASS',flush=True)

def publish():
 q=json.loads((R/'revision/cone_original_restoration_pdf_checks.json').read_text(encoding='utf8'))
 s=json.loads((R/'revision/cone_original_source_package_checks.json').read_text(encoding='utf8'))
 assert q['visual_review_status']=='PASS' and s['status']=='PASS'
 assert sha(R/'cpc_new_CPCstyle_CPC_v4.tex')==s['tex_sha256']
 assert sha(R/q['pdf'])==q['sha256'] and sha(Z)==s['sha256']
 O.mkdir(exist_ok=True)
 main=R/'output/pdf/manuscript_v4_original_cone_restored.pdf';shutil.copy2(R/q['pdf'],main)
 copies={main:O/'01_修正论文_原钝锥图已恢复_词句标红.pdf',Z:O/Z.name,
  R/'revision/逐字修订对照.html':O/'02_逐字修订对照.html',
  R/'results/five_degree_cone_search/搜索结论_中文.md':O/'03_5度结果搜索结论.md',
  R/'results/five_degree_cone_search/追加原生重启核对.md':O/'04_原生重启核对.md',
  R/'results/five_degree_cone_search/native_restart_record_audit.json':O/'05_原生重启核对数据.json'}
 for src,dest in copies.items():shutil.copy2(src,dest);assert sha(src)==sha(dest)
 readme='''本轮交付：原钝锥网格/云图已恢复到论文第27页，完整U、P色标保留；正文和图注的新增/替换仍为词句级红字。
论文为46页。源包已独立解压并完成三轮编译，逐页文本与交付PDF一致。
第二张图（图9）本轮保持原状，正文明确其几何对应问题仍待解决；未将新找出的5度代表性场冒称为已收敛结果。
5度结果及Git版本的详细结论见03；候选场和审计文件在F:\\article\\博士\\cpc\\cpc_v4\\results\\five_degree_cone_search。
本轮未启动求解器、MPI或长算，没有修改dd59基准代码、原始结果、历史频率、旧帧和FFT。
上一轮回复PDF/进度为历史记录，不随这次仅恢复原图而自动变为最终回复；有效状态仍为18完成、11部分、2主要待算，R1.9a待匹配结果验收。
'''
 (O/'README_先读.txt').write_text(readme,encoding='utf8')
 files={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in O.iterdir() if p.is_file() and p.name!='DELIVERY_MANIFEST.json'}
 m=dict(date='2026-11-26',folder=O.relative_to(R).as_posix(),manuscript=main.relative_to(R).as_posix(),manuscript_tex='cpc_new_CPCstyle_CPC_v4.tex',tex_sha256=s['tex_sha256'],pdf_sha256=q['sha256'],pages=q['pages'],latex_archive=Z.relative_to(R).as_posix(),latex_archive_sha256=s['sha256'],restored_figure=8,restored_figure_page=27,second_figure_replaced=False,review_counts=dict(complete=18,partial=11,long_compute_hold=2),readiness='working_revision_cone_validation_claims_on_hold',search_report='results/five_degree_cone_search/搜索结论_中文.md',solver_executed_this_round=False,production_runs_launched=False,frequency_frames_fft_modified=False,files=files,
  previous_replies='output/pdf/审稿意见逐条回复_中文修订稿.pdf',previous_replies_status='Historical snapshot; geometry audit reopened R1.9a; not regenerated in this image-restoration turn')
 dump(O/'DELIVERY_MANIFEST.json',m)
 current=R/'revision/current_delivery.json';hist=R/'revision/history/pre_cone_original_restoration_20261126/current_delivery_before_publish.json'
 if not hist.exists():shutil.copy2(current,hist)
 dump(current,m)
 pointer=R/'revision/cone_figure_current_preview.json'
 if pointer.exists():
  v=json.loads(pointer.read_text(encoding='utf8'));v.update(original_figure_paper_replaced=True,original_figure_page=27,second_figure_paper_replaced=False,manuscript=m['manuscript'],search_report=m['search_report']);v.pop('paper_replaced',None);dump(pointer,v)
 pointer=R/'revision/temperature_figure_current_preview.json'
 if pointer.exists():
  v=json.loads(pointer.read_text(encoding='utf8'));v['manuscript']=m['manuscript'];dump(pointer,v)
 d=R/'revision/delivery_manifest.json';old=json.loads(d.read_text(encoding='utf8'));old.update(current_manuscript_pdf=m['manuscript'],tex_sha256=m['tex_sha256'],pdf_sha256=m['pdf_sha256'],pdf_pages=m['pages'],current_latex_archive=m['latex_archive'],paper_delivery_manifest='revision/current_delivery.json',reviewer_progress_counts=m['review_counts'],readiness=m['readiness'],long_production_runs_launched=False);dump(d,old)
 a=R/'README.md';text=a.read_text(encoding='utf8')
 heading='# CPC v4 返修工作区\n\n'
 note='最新原图恢复稿：[46页红字论文](output/pdf/manuscript_v4_original_cone_restored.pdf)，图8位于第27页；[匹配源包]('+m['latex_archive']+')，已独立编译核对。图9未替换，5°候选尚无完整收敛证据，见[本机及Git搜索结论]('+m['search_report']+')。以下旧入口为历史记录。\n\n'
 text=text.replace(heading,heading+note,1);a.write_text(text,encoding='utf8')
 a=R/'AGENTS.md';text=a.read_text(encoding='utf8')+'\n- 2026-11-26按作者最新要求：图8已恢复原网格和原云图，完整U/P色标保留，原图像素不变。新主PDF为`output/pdf/manuscript_v4_original_cone_restored.pdf`（46页，图8在第27页），源包及校验见`revision/current_delivery.json`。图9暂未替换；实际5度的Git代表性场已找到，但无完整稳态收敛接受证据，本机四步短测不可冒称稳态；详见`results/five_degree_cone_search/搜索结论_中文.md`。本轮只恢复图片和做只读搜索/后处理，没有运行求解器或长算，没有更换dd59代码基准。有效审稿进度18/11/2，旧回复PDF是历史快照。\n';a.write_text(text,encoding='utf8')
 print(json.dumps(dict(folder=str(O),pages=q['pages'],figure8_page=27,source_zip_verified=True,long_runs=False),ensure_ascii=False),flush=True)

if __name__=='__main__':
 if sys.argv[1]=='package':package()
 elif sys.argv[1]=='publish':publish()
 else:raise SystemExit('Use package or publish')
