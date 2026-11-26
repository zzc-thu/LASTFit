"""Final PDF extraction/color/bounds audit and Poppler layout previews."""
from pathlib import Path
import sys, subprocess, json, shutil, hashlib
sys.path.insert(0,r'F:\article\博士\cpc\cpc_v3_work_materials_20261011\figure_revision\python_packages')
import fitz
from PIL import Image, ImageOps, ImageDraw

root=Path(__file__).resolve().parents[1]
src=root/'tmp/manuscript_v4_text_revision.pdf'
out=root/'output/pdf/manuscript_v4_text_revision.pdf'
out.parent.mkdir(parents=True,exist_ok=True)
shutil.copy2(src,out)
doc=fitz.open(out)
qa=root/'tmp/pdf_qa_v4';qa.mkdir(parents=True,exist_ok=True)
page_info=[]; alltext=[];outside=[]
needles=['Spatial Discretization','Discrete tangent consistency criteria','Characteristic Decomposition','Conclusions','At the reported forcing amplitude','Update-based convergence','687.01884']
selected={'Abstract':1}
for i,page in enumerate(doc):
    txt=page.get_text(); alltext.append(txt)
    for word in needles:
        if word in txt:selected.setdefault(word,i+1)
    counts={};ntext=0
    for b in page.get_text('dict')['blocks']:
        for line in b.get('lines',[]):
            for s in line['spans']:
                color=str(s['color']);counts[color]=counts.get(color,0)+len(s['text']);ntext+=len(s['text'])
                x0,y0,x1,y1=s['bbox']
                if x0<-1 or y0<-1 or x1>page.rect.width+1 or y1>page.rect.height+1:
                    outside.append(dict(page=i+1,text=s['text'],bbox=s['bbox']))
    page_info.append(dict(page=i+1,characters=ntext,colors=counts))
text='\n\f\n'.join(alltext)
(qa/'manuscript_text.txt').write_text(text,encoding='utf-8')
log=(root/'tmp/manuscript_v4_text_revision.log').read_text(encoding='utf-8',errors='replace')
undefined=[line for line in log.splitlines() if 'undefined' in line.lower() or 'Rerun to get' in line or 'Label(s) may have changed' in line]
bad_char='\ufffd' in text
image_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'Figure').glob('*.png')}
baseline_images=root.parent/'cpc_v3/Figure'
unchanged_images=all((baseline_images/name).exists() and hashlib.sha256((baseline_images/name).read_bytes()).hexdigest()==sha for name,sha in image_hashes.items())
result=dict(pages=len(doc),pdf_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),undefined_or_unstable_references=undefined,replacement_character_present=bad_char,off_page_text=outside,red_text_characters=sum(p['colors'].get(str(0xff0000),0) for p in page_info),black_text_characters=sum(p['colors'].get('0',0) for p in page_info),image_count=len(image_hashes),images_equal_to_v3=unchanged_images,selected_pages=selected,page_info=page_info,scope='Text/formula/redline and layout audit. Original scientific images/results were not recomputed.')
(root/'revision/pdf_revision_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
assert not undefined,undefined
assert not outside,outside
assert not bad_char
assert result['red_text_characters']>10000 and result['black_text_characters']>10000
assert unchanged_images
poppler=shutil.which('pdftoppm')
if not poppler: raise RuntimeError('Poppler pdftoppm unavailable')
subprocess.run([poppler,'-r','65','-png',str(out),str(qa/'page')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
images=sorted(qa.glob('page-*.png'),key=lambda p:int(p.stem.split('-')[-1]))
thumb_w,thumb_h=280,410
for batch in range(0,len(images),12):
    sheet=Image.new('RGB',(thumb_w*4,thumb_h*3),'#dddddd')
    draw=ImageDraw.Draw(sheet)
    for j,p in enumerate(images[batch:batch+12]):
        im=Image.open(p).convert('RGB');im.thumbnail((thumb_w-12,thumb_h-27))
        x=(j%4)*thumb_w+(thumb_w-im.width)//2;y=(j//4)*thumb_h+22
        sheet.paste(im,(x,y));draw.text(((j%4)*thumb_w+10,(j//4)*thumb_h+5),str(batch+j+1),fill='black')
    sheet.save(qa/f'contact-{batch//12+1}.png')
for page in sorted(set(selected.values())):
    subprocess.run([poppler,'-f',str(page),'-l',str(page),'-r','125','-singlefile','-png',str(out),str(qa/f'detail-{page}')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
print(json.dumps({k:v for k,v in result.items() if k!='page_info'},ensure_ascii=False))
