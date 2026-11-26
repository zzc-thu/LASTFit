"""Publish and render the compiled GCL redline, preserving earlier QA."""
from pathlib import Path
import hashlib, json, re, shutil, subprocess, sys
sys.path.insert(0,r'F:\article\博士\cpc\cpc_v3_work_materials_20261011\figure_revision\python_packages')
import fitz
from PIL import Image, ImageDraw

R=Path(__file__).resolve().parents[1]
job='manuscript_v4_gcl_revision'
src=R/'tmp'/f'{job}.pdf'
out=R/'output/pdf'/f'{job}.pdf'
qa=R/'tmp/pdf_qa_gcl';qa.mkdir(exist_ok=True)
log=(R/'tmp'/f'{job}.log').read_text(encoding='utf-8',errors='replace')
undefined=[s for s in log.splitlines() if 'undefined' in s.lower() or 'Rerun to get' in s or 'Label(s) may have changed' in s]
assert not undefined, undefined
assert 'Fatal error' not in log
shutil.copy2(src,out)
doc=fitz.open(out); alltext=[]; outside=[]; page_info=[]; selected={}
needles=['Spatial Discretization','Nonlinear--tangent consistency','Nonlinear–tangent consistency','Geometric conservation and free-stream preservation','Joint (','Moving-grid free-stream','Independent analytic geometry','Discrete Conservative Metrics','LNS entry','Conclusions','687.01884']
for i,page in enumerate(doc):
    txt=page.get_text();alltext.append(txt)
    for s in needles:
        if s in txt: selected.setdefault(s,i+1)
    colors={};n=0
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',[]):
            for span in line['spans']:
                colors[str(span['color'])]=colors.get(str(span['color']),0)+len(span['text']);n+=len(span['text'])
                x0,y0,x1,y1=span['bbox']
                if x0 < -1 or y0 < -1 or x1>page.rect.width+1 or y1>page.rect.height+1:
                    outside.append(dict(page=i+1,text=span['text'],bbox=span['bbox']))
    page_info.append(dict(page=i+1,characters=n,colors=colors))
txt='\n\f\n'.join(alltext)
(qa/'manuscript_text.txt').write_text(txt,encoding='utf-8')
assert '\ufffd' not in txt
assert not outside, outside
assert not re.search(r'\?\?',txt)
assert not re.search(r'Appendix\s+Appendix',txt)
assert 'dedicated primal implementation' not in txt
assert 'not completed Taylor-test results' not in txt
assert len(doc)>=40
manifest=json.loads((R/'revision/gcl_manuscript_manifest.json').read_text(encoding='utf-8'))
for name,sha in manifest['original_figures'].items():
    assert hashlib.sha256((R/'Figure'/name).read_bytes()).hexdigest()==sha
    assert hashlib.sha256((R.parent/'cpc_v3/Figure'/name).read_bytes()).hexdigest()==sha
native=json.loads((R/'results/operator_taylor/acceptance_gcl_04/suite_metadata.json').read_text(encoding='utf-8-sig'))
src_ok=[]
for name,sha in native['source_sha256'].items():
    p=R/'code/LASTFit_gcl_repair'/name.replace('\\','/')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha, name
    src_ok.append(name)
res=dict(pages=len(doc),pdf_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),undefined_or_unstable_references=undefined,off_page_text=outside,replacement_character_present=False,red_text_characters=sum(p['colors'].get(str(0xff0000),0) for p in page_info),black_text_characters=sum(p['colors'].get('0',0) for p in page_info),original_figures_unchanged=23,native_suite_sources_verified=len(src_ok),code_modified_this_step=False,new_production_runs=False,selected_pages=selected,page_info=page_info)
assert res['red_text_characters']>10000 and res['black_text_characters']>10000
(R/'revision/gcl_pdf_checks.json').write_text(json.dumps(res,ensure_ascii=False,indent=2),encoding='utf-8')
poppler=shutil.which('pdftoppm');assert poppler
subprocess.run([poppler,'-r','55','-png',str(out),str(qa/'page')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
images=sorted(qa.glob('page-*.png'),key=lambda p:int(p.stem.split('-')[-1]))
assert len(images)==len(doc)
w,h=280,410
for batch in range(0,len(images),12):
    sheet=Image.new('RGB',(4*w,3*h),'#ddd');draw=ImageDraw.Draw(sheet)
    for j,p in enumerate(images[batch:batch+12]):
        im=Image.open(p).convert('RGB');im.thumbnail((w-12,h-28))
        x=j%4*w+(w-im.width)//2;y=j//4*h+22
        sheet.paste(im,(x,y));draw.text((j%4*w+10,j//4*h+5),str(batch+j+1),fill='black')
    sheet.save(qa/f'contact-{batch//12+1}.png')
# Include all new methodology and verification pages and the metric appendix.
pages=set(selected.values())|set(range(8,11))|set(range(16,20))|set(range(38,41))
for page in sorted(pages):
    if page<=len(doc):
        subprocess.run([poppler,'-f',str(page),'-l',str(page),'-r','110','-singlefile','-png',str(out),str(qa/f'detail-{page}')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
print(json.dumps({k:v for k,v in res.items() if k!='page_info'},ensure_ascii=False,indent=2))
