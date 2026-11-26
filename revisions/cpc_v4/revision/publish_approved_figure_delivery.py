"""Package the author-approved revision and verify an extracted standalone build."""
from pathlib import Path
import hashlib,json,re,shutil,subprocess,sys,zipfile
R=Path(__file__).resolve().parents[1]
D=R/'revision'; T=R/'tmp/approved_figure_20261126'
OUT=R/'output/Revision_20261126_Approved_Figure'
ZIP=R/'output/LASTFit_CPC_v4_Approved_Figure_LaTeX_Source_20261126.zip'
MAIN='cpc_new_CPCstyle_CPC_v4.tex'
LATEX='F:/texlive/2023/bin/windows/xelatex.exe'
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def pdftext(p):
    with fitz.open(p) as doc:return [x.get_text() for x in doc]

def prepare():
    text=(R/MAIN).read_text(encoding='utf8')
    images=sorted(set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',text)))
    paths=[MAIN]+images+[
      'revision/responses_approved_figure_cn.tex','revision/completed_responses_cn.tex',
      'revision/reviewer_progress.tex','revision/审稿意见逐条回复_中文修订稿.md',
      'revision/已完成审稿意见逐条回复_中文.md','revision/逐字修订对照.html',
      'revision/审稿意见完成进度_红字版.html','revision/审稿意见逐条任务表.csv',
      'revision/responses_approved_figure_cn.json','revision/reviewer_progress.json',
      'revision/approved_figure_manuscript_changes.json','revision/approved_figure_paper_checks.json',
      'revision/近壁5p50等值线误入实体的修正说明.html',
      'inputs/reference_comparison/zhong1998_figure16.png',
      'results/available_restart_audit/circular_cylinder_midspan.npz',
      'Long_Calculation_Cases/Required_20261126/README_先读.md',
      'Long_Calculation_Cases/Required_20261126/case索引.csv']
    paths += [p.relative_to(R).as_posix() for p in sorted((R/'results/temperature_wall_intrusion_repaired').iterdir()) if p.is_file() and p.name!='README_中文.txt']
    assert 'figures_new/short_completion/cylinder_temperature_threeway_wall_intrusion_repaired.pdf' in images
    assert 'figures_new/short_completion/cylinder_temperature_fullfield.pdf' not in images
    entries={p:(R/p).read_bytes() for p in paths}
    readme='''CPC v4 修订材料，2026-11-26

主文件：cpc_new_CPCstyle_CPC_v4.tex。保留词句为黑色，新增/替换词句为红色；删除见revision/逐字修订对照.html。
在解压后的根目录用XeLaTeX连续编译三次。正文内置参考文献，不需要BibTeX。
需要TeX Live中的elsarticle、fontspec、subfigure等标准包以及Times New Roman字体。
中文回复：从根目录用XeLaTeX编译revision/responses_approved_figure_cn.tex两次；需要ctex和SimSun。
中文进度：同样编译revision/reviewer_progress.tex两次。

图4(c)使用作者确认的全场三组曲线图。上下半幅原图独立标定；近壁、标签遮挡及出口推断段只作展示，不提供独立定量验证。5.50级及6.00至6.75级遮挡段的来源和重建方式见正文和修订记录。
附带原图、参考曲线坐标、重建记录和既有计算场以保存来源；本包不承诺通过附带记录一键重新提取所有历史图像。
当前31项审稿意见：19项完整完成，10项部分完成，2项主要待补算。本包为返修工作稿，不表示全部审稿要求已完成。
待算11个case的索引附在Long_Calculation_Cases/Required_20261126；完整输入/源程序仍在工作区同名目录，未在本LaTeX包中重复收录。
本轮没有启动生产计算；历史频率、旧帧和FFT不变。该压缩包是论文LaTeX源包，不是求解器代码交付。
'''
    entries['README_编译与范围.txt']=readme.encode('utf8')
    listing={p:hashlib.sha256(b).hexdigest() for p,b in entries.items()}
    entries['SOURCE_MANIFEST.json']=json.dumps(dict(files=listing,graphics=images,code_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',production_runs_launched=False),ensure_ascii=False,indent=2).encode('utf8')
    ZIP.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(ZIP,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p,b in sorted(entries.items()):z.writestr(p,b)
    target=T/'source_check'
    target.mkdir(exist_ok=True)
    with zipfile.ZipFile(ZIP) as z:
        assert z.testzip() is None
        for n in z.namelist():assert not Path(n).is_absolute() and '..' not in Path(n).parts
        z.extractall(target)
    for p,expected in listing.items():assert sha(target/p)==expected,p
    bdir=target/'build';bdir.mkdir(exist_ok=True)
    for n in range(1,4):
        log=bdir/f'pass-{n}.txt'
        with log.open('w',encoding='utf8') as f:
            p=subprocess.run([LATEX,'-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder','-output-directory=build','-jobname=source_check',MAIN],cwd=target,stdout=f,stderr=subprocess.STDOUT)
        if p.returncode:raise RuntimeError(log.read_text(encoding='utf8',errors='replace')[-5000:])
        print('Standalone source package build pass',n,'completed',flush=True)
    final_log=(bdir/'source_check.log').read_text(encoding='utf8',errors='replace')
    for error in ['Missing character:','There were undefined references','undefined on input line','Float too large for page','Overfull \\vbox']:assert error not in final_log,error
    reference=T/'manuscript_v4_approved_figure/manuscript_v4_approved_figure.pdf'
    a=pdftext(reference);b=pdftext(bdir/'source_check.pdf')
    assert len(a)==len(b)==45
    assert [' '.join(x.split()) for x in a]==[' '.join(x.split()) for x in b],'Page text differs'
    dump(D/'approved_figure_source_package_checks.json',dict(status='PASS',zip=ZIP.relative_to(R).as_posix(),zip_sha256=sha(ZIP),files=len(entries),graphics=len(images),pages=45,extracted_compile_passes=3,all_graphic_hashes_match=True,page_text_matches_current_manuscript=True,source_tex_sha256=sha(target/MAIN)))
    print('Source ZIP verified',ZIP,flush=True)

def publish():
    paper=json.loads((D/'approved_figure_paper_checks.json').read_text(encoding='utf8'))
    replies=json.loads((D/'approved_figure_responses_checks.json').read_text(encoding='utf8'))
    source=json.loads((D/'approved_figure_source_package_checks.json').read_text(encoding='utf8'))
    assert paper['visual_review_status']=='PASS' and source['status']=='PASS'
    for job in ['responses_approved_figure_cn','completed_responses_cn','reviewer_progress']:assert replies[job]['visual_review_status']=='PASS'
    assert sha(R/MAIN)==paper['tex_sha256']==source['source_tex_sha256']
    assert sha(ZIP)==source['zip_sha256']
    OUT.mkdir(parents=True,exist_ok=True)
    copies={
      paper['pdf']:['output/pdf/manuscript_v4_approved_figure_revision.pdf','output/Revision_20261126_Approved_Figure/01_修正手稿_词句标红.pdf'],
      replies['responses_approved_figure_cn']['pdf']:['output/pdf/审稿意见逐条回复_中文修订稿.pdf','output/Revision_20261126_Approved_Figure/02_审稿意见逐条回复_中文.pdf'],
      replies['reviewer_progress']['pdf']:['output/pdf/审稿意见完成进度_红字版.pdf','output/Revision_20261126_Approved_Figure/03_审稿意见完成进度_红字版.pdf'],
      replies['completed_responses_cn']['pdf']:['output/pdf/已完成审稿意见逐条回复_中文.pdf'],
      'revision/审稿意见逐条回复_中文修订稿.md':['output/Revision_20261126_Approved_Figure/02_审稿意见逐条回复_中文_可编辑.md'],
      'revision/逐字修订对照.html':['output/Revision_20261126_Approved_Figure/05_逐字修订对照.html'],
      ZIP.relative_to(R).as_posix():['output/Revision_20261126_Approved_Figure/'+ZIP.name]}
    backup=D/'history/pre_approved_figure_20261126/published_files';backup.mkdir(exist_ok=True)
    for src,dests in copies.items():
        for dest in dests:
            p=R/dest;p.parent.mkdir(parents=True,exist_ok=True)
            if p.exists() and not (backup/p.name).exists():shutil.copy2(p,backup/p.name)
            shutil.copy2(R/src,p);assert sha(p)==sha(R/src)
    data=json.loads((D/'responses_approved_figure_cn.json').read_text(encoding='utf8'))
    pending=['待完成事项与补算清单（2026-11-26）','当前19项完整完成、10项部分完成、2项主要待补算；以下待完成内容尚无新的结果，不表示均需长算。','']
    for v in data['records']:
        if v['state']=='complete':continue
        pending+= [v['ID']+'：'+v['title']]+['  - '+s for s in v['remaining']]+['']
    pending+=['必要长算仍为以下11个case，均未启动：',(R/'Long_Calculation_Cases/Required_20261126/case索引.csv').read_text(encoding='utf-8-sig'),
      '完整一case一文件夹位于：F:\\article\\博士\\cpc\\cpc_v4\\Long_Calculation_Cases\\Required_20261126',
      '先验收共同基流，再进行匹配NS/LNS响应；不得将旧重启初值当作已验收基流。出口影响、时间步细化及性能测试按现有计划和证据另行处理。']
    (OUT/'04_待完成事项与补算清单.txt').write_text('\n'.join(pending),encoding='utf8')
    readme='''本目录为2026-11-26本轮交付入口。
01：45页修正论文，图4(c)已换成作者确认的三组温度等值线；新增/替换词句红字，保留词句黑色。
02：中文逐条回复，覆盖31项，包含原审稿意见、回复、修改位置、证据及待补内容；另有可编辑Markdown。
03：红字完成进度。04：尚未完成的具体要求及11个未启动case。05：逐字修订对照，包含删除记录。
ZIP：与01匹配的LaTeX源文件及全部引用图片，已独立解压并连续编译三次，45页逐页文本一致。

当前19项完整完成、10项部分完成、2项主要待补算，仍为返修工作稿，尚不能称为审稿意见全部完成的提交终稿。
参考温度图中遮挡、近壁和出口部分含明确披露的重建，仅作定性展示，不作为独立定量精度证据。
本轮没有启动长时间计算，没有改动历史频率、旧帧及FFT。
此前不同名称PDF和压缩包为历史版本；请以本目录及revision/current_delivery.json为准。
'''
    (OUT/'README_先读.txt').write_text(readme,encoding='utf8')
    files={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in OUT.iterdir() if p.is_file() and p.name!='DELIVERY_MANIFEST.json'}
    manifest=dict(date='2026-11-26',folder=OUT.relative_to(R).as_posix(),manuscript='output/pdf/manuscript_v4_approved_figure_revision.pdf',manuscript_tex=MAIN,tex_sha256=sha(R/MAIN),pdf_sha256=paper['pdf_sha256'],pages=45,
      replies='output/pdf/审稿意见逐条回复_中文修订稿.pdf',progress='output/pdf/审稿意见完成进度_红字版.pdf',latex_archive=ZIP.relative_to(R).as_posix(),latex_archive_sha256=sha(ZIP),review_counts=dict(complete=19,partial=10,long_compute_hold=2),original_quotes_sha256=data['original_quotes_sha256'],figure=paper['figure'],figure_sha256=paper['figure_sha256'],
      readiness='working_revision_with_pending_results',long_case_pack='Long_Calculation_Cases/Required_20261126',prepared_cases=11,production_runs_launched=False,frequency_frames_fft_modified=False,files=files,
      qa=['revision/approved_figure_paper_checks.json','revision/approved_figure_responses_checks.json','revision/approved_figure_source_package_checks.json'])
    dump(OUT/'DELIVERY_MANIFEST.json',manifest);dump(D/'current_delivery.json',manifest)
    old=D/'delivery_manifest.json';hist=D/'history/pre_approved_figure_20261126/delivery_manifest.json'
    if not hist.exists():shutil.copy2(old,hist)
    m=json.loads(old.read_text(encoding='utf8'));m.update(tex_sha256=manifest['tex_sha256'],pdf_sha256=manifest['pdf_sha256'],pdf_pages=45,current_manuscript_pdf=manifest['manuscript'],current_latex_archive=manifest['latex_archive'],paper_delivery_manifest='revision/current_delivery.json',reviewer_progress_counts=manifest['review_counts'],long_case_pack=manifest['long_case_pack'],current_case_pack=manifest['long_case_pack'],long_case_directories=11,current_full_chinese_replies=manifest['replies'],readiness=manifest['readiness'],long_production_runs_launched=False)
    dump(old,m)
    ptr=D/'temperature_figure_current_preview.json';p=json.loads(ptr.read_text(encoding='utf8'));p.update(preview_only=False,paper_replaced=True,manuscript=manifest['manuscript'],figure_page=21,delivery_manifest='revision/current_delivery.json');dump(ptr,p)
    mainread=R/'README.md';s=mainread.read_text(encoding='utf8')
    s=s.replace('output/pdf/manuscript_v4_reused_results.pdf',manifest['manuscript']).replace('output/LASTFit_CPC_v4_Centerline_Calibrated_LaTeX_Source.zip',manifest['latex_archive']).replace('[中文逐条回复PDF](output/pdf/已完成审稿意见逐条回复_中文.pdf)','[中文31项逐条回复PDF](output/pdf/审稿意见逐条回复_中文修订稿.pdf)')
    lines=s.splitlines()
    for i,line in enumerate(lines):
        if line.startswith('- 图4(c)只标定'):
            lines[i]='- 图4(c)采用作者确认的三组温度等值线：本文、上半幅Kopriva谱方法和下半幅Zhong五阶方法。两半幅独立按壁面/出口笔画中心及驻点轴标定；共同范围为(x−x_n)/R=-0.54至1、y/R=-2.70至0。所有参考线位于实体之外；正文逐项披露近壁、标签及出口遮挡段的重建，这些段仅作展示，排除于独立定量验证。原101×61计算节点不变，16倍双线性细分仅改善显示。'
    s='\n'.join(lines)+'\n';s=s.replace('本轮匹配关系见revision/reused_results_paper_delivery.json','本轮匹配关系见revision/current_delivery.json')
    s=s.replace('# CPC v4 返修工作区\n','# CPC v4 返修工作区\n\n最新整理入口：[2026-11-26论文及回复](output/Revision_20261126_Approved_Figure/README_先读.txt)，匹配校验见[当前交付清单](revision/current_delivery.json)。\n',1)
    mainread.write_text(s,encoding='utf8')
    a=R/'AGENTS.md';s=a.read_text(encoding='utf8')
    s+='\n- 2026-11-26作者确认最终预览后，本轮入口为`output/Revision_20261126_Approved_Figure`及`revision/current_delivery.json`，覆盖上述旧论文/图4(c)/源包入口。主PDF为`output/pdf/manuscript_v4_approved_figure_revision.pdf`，45页；图4(c)第21页采用本文、上半幅谱方法、下半幅五阶方法三组参考。正文披露各遮挡段重建来源，仅作定性展示。词句级红字和删除对照保留；31项中文逐条回复及进度同步，19完成/10部分/2主要待算，11case均未启动。匹配源ZIP为`output/LASTFit_CPC_v4_Approved_Figure_LaTeX_Source_20261126.zip`，独立解压三遍编译及逐页文本核对通过；不得重跑旧发布脚本覆盖。\n'
    a.write_text(s,encoding='utf8')
    print(json.dumps(dict(folder=str(OUT),files=len(files),pages=45,counts=manifest['review_counts'],status='PUBLISHED_AND_VERIFIED'),ensure_ascii=False),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='publish':publish()
    else:raise SystemExit('Use prepare or publish')
