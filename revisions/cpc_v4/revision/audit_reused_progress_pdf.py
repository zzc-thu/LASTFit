from pathlib import Path
import json,hashlib,shutil,sys
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
from PIL import Image,ImageDraw
source=R/'tmp/reviewer_progress_reused.pdf'
assert 'Missing character:' not in (R/'tmp/reviewer_progress_reused.log').read_text(encoding='utf-8',errors='replace')
doc=fitz.open(source);text='';outside=[];red=0;black=0
qa=R/'tmp/progress_qa_reused';qa.mkdir(exist_ok=True)
images=[]
for i,p in enumerate(doc):
    text+=p.get_text()
    for b in p.get_text('dict')['blocks']:
        for line in b.get('lines',[]):
            for span in line['spans']:
                a,b0,c,d=span['bbox'];color=span['color']
                if min(a,b0)<-1 or c>p.rect.width+1 or d>p.rect.height+1:outside.append([i+1,span['text']])
                if color==0:black+=len(span['text'])
                elif color>>16>150 and color&0xffff<0x2020:red+=len(span['text'])
    pix=p.get_pixmap(matrix=fitz.Matrix(.55,.55));path=qa/f'page-{i+1}.png';pix.save(path);images.append(path)
    if i in [2,4]:p.get_pixmap(matrix=fitz.Matrix(1.1,1.1)).save(qa/f'detail-{i+1}.png')
assert not outside and '\ufffd' not in text and red>3000 and black>3000
flat=text.replace(' ','').replace('\n','')
assert '完整完成19条' in flat and '11个' in flat
sheet=Image.new('RGB',(4*280,((len(images)+3)//4)*420),'#ddd');draw=ImageDraw.Draw(sheet)
for i,path in enumerate(images):
    im=Image.open(path).convert('RGB');im.thumbnail((270,390));sheet.paste(im,(i%4*280+(280-im.width)//2,i//4*420+24));draw.text((i%4*280+10,i//4*420+5),str(i+1),fill='black')
sheet.save(qa/'contact.png')
target=R/'output/pdf/审稿意见完成进度_红字版.pdf'
old=R/'revision/history/pre_reused_results_20261126/审稿意见完成进度_红字版.pdf'
if target.exists() and not old.exists():shutil.copy2(target,old)
shutil.copy2(source,target)
record=dict(pages=len(doc),off_page_text=outside,red_characters=red,black_characters=black,
 pdf_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),progress_counts=dict(complete=19,partial=10,long_compute_hold=2),
 case_count=11,visual_review_status='AWAITING_VISUAL_REVIEW')
(R/'revision/reviewer_progress_reused_pdf_checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(record,ensure_ascii=False,indent=2))
