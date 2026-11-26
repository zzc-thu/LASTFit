from pathlib import Path
import hashlib,json,re,shutil,subprocess,sys
sys.path.insert(0,r'F:\article\博士\cpc\cpc_v3_work_materials_20261011\figure_revision\python_packages')
import fitz
from PIL import Image,ImageDraw
R=Path(__file__).resolve().parents[1];job='manuscript_v4_reused_results'
out=R/'output/pdf'/f'{job}.pdf';qa=R/'tmp/pdf_qa_reused_results_centerline';qa.mkdir(exist_ok=True)
log=(R/'tmp'/f'{job}.log').read_text(encoding='utf-8',errors='replace')
warnings=[s for s in log.splitlines() if 'undefined' in s.lower() or 'Rerun to get' in s or 'Label(s) may have changed' in s]
assert not warnings,warnings
shutil.copy2(R/'tmp'/f'{job}.pdf',out)
doc=fitz.open(out);alltext=[];outside=[];pages=[];selected={}
needles=['Implicit actions and production-grid initialization','Temporal integration checks',
         'For a dimensional ideal-air interpretation','The DPLUR line matrices',
         'Reproducibility and Software Availability','The native verification',
         'Discrete Conservative Metrics','Conclusions','687.01884','The released','The temperature comparison','The plotted output time','A separate interface repair','Windward-minus-leeward']
for i,p in enumerate(doc):
    txt=p.get_text();alltext.append(txt)
    for word in needles:
        if word in txt:selected.setdefault(word,i+1)
    colors={}
    for b in p.get_text('dict')['blocks']:
        for line in b.get('lines',[]):
            for s in line['spans']:
                colors[str(s['color'])]=colors.get(str(s['color']),0)+len(s['text'])
                a,c,d,e=s['bbox']
                if a<-1 or c<-1 or d>p.rect.width+1 or e>p.rect.height+1:outside.append(dict(page=i+1,text=s['text'],bbox=s['bbox']))
    pages.append(dict(page=i+1,colors=colors))
text='\n\f\n'.join(alltext)
assert not outside,outside
assert '\ufffd' not in text and not re.search(r'Appendix\s+Appendix',text) and not re.search(r'\?\?',text)
assert 'Implicit actions and production-grid initialization' in text
assert 'Fortran 2003/2008' in text
assert '10.3000' in text and '287.05' in text
assert '18.42' not in text and '74.40' in text
assert '2.6%' in text and '0.8%' in text and 'Kopriva' in text
assert '39 checks' in text and '45-frame' in text
g=json.loads((R/'revision/gcl_manuscript_manifest.json').read_text(encoding='utf-8'))
for name,sha in g['original_figures'].items():
    assert hashlib.sha256((R/'Figure'/name).read_bytes()).hexdigest()==sha
    assert hashlib.sha256((R.parent/'cpc_v3/Figure'/name).read_bytes()).hexdigest()==sha
m=json.loads((R/'code/LASTFit_implicit_repair/repair_manifest.json').read_text(encoding='utf-8'))
for c in m['changes']:assert hashlib.sha256((R/'code/LASTFit_implicit_repair'/c['path']).read_bytes()).hexdigest()==c['sha256']
checks=dict(pages=len(doc),pdf_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),tex_sha256=hashlib.sha256((R/'cpc_new_CPCstyle_CPC_v4.tex').read_bytes()).hexdigest(),undefined_or_unstable_references=warnings,off_page_text=outside,original_figures_unchanged=23,source_patch_files_verified=len(m['changes']),production_flows_regenerated=False,frequency_sampling_changed=False,selected_pages=selected,page_info=pages,red_text_characters=sum(p['colors'].get(str(0xff0000),0) for p in pages),black_text_characters=sum(p['colors'].get('0',0) for p in pages))
assert checks['red_text_characters']>10000 and checks['black_text_characters']>10000
(R/'revision/reused_results_pdf_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
(qa/'manuscript_text.txt').write_text(text,encoding='utf-8')
poppler=shutil.which('pdftoppm');assert poppler
subprocess.run([poppler,'-r','55','-png',str(out),str(qa/'page')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
images=sorted(qa.glob('page-*.png'),key=lambda p:int(p.stem.split('-')[-1]));assert len(images)==len(doc)
w,h=280,410
for batch in range(0,len(images),12):
    sheet=Image.new('RGB',(w*4,h*3),'#ddd');draw=ImageDraw.Draw(sheet)
    for j,p in enumerate(images[batch:batch+12]):
        im=Image.open(p).convert('RGB');im.thumbnail((w-12,h-28))
        sheet.paste(im,(j%4*w+(w-im.width)//2,j//4*h+22));draw.text((j%4*w+10,j//4*h+5),str(batch+j+1),fill='black')
    sheet.save(qa/f'contact-{batch//12+1}.png')
details=set(selected.values())|{13,14,18,19,20,32,33,34,39,40}
for page in sorted(details):
    if page<=len(doc):subprocess.run([poppler,'-f',str(page),'-l',str(page),'-r','110','-singlefile','-png',str(out),str(qa/f'detail-{page}')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
print(json.dumps({k:v for k,v in checks.items() if k!='page_info'},ensure_ascii=False,indent=2))
