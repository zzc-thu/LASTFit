"""Render and verify the Chinese completed-subset response PDF."""
from pathlib import Path
import sys,json,hashlib,shutil
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
from PIL import Image,ImageDraw
source=R/'tmp/completed_responses_cn.pdf'
log=(R/'tmp/completed_responses_cn.log').read_text(encoding='utf-8',errors='replace')
assert 'Missing character:' not in log,'Missing glyph in the Chinese reply PDF'
record=json.loads((R/'revision/completed_responses_cn.json').read_text(encoding='utf-8'))
assert len(record['records'])==19
doc=fitz.open(source);text='';outside=[];images=[]
qa=R/'tmp/completed_responses_cn_qa';qa.mkdir(exist_ok=True)
for i,p in enumerate(doc):
 text+=p.get_text()
 for b in p.get_text('dict')['blocks']:
  for line in b.get('lines',[]):
   for span in line['spans']:
    a,b0,c,d=span['bbox']
    if min(a,b0)<-1 or c>p.rect.width+1 or d>p.rect.height+1:outside.append([i+1,span['text']])
 path=qa/f'page-{i+1}.png';p.get_pixmap(matrix=fitz.Matrix(.65,.65)).save(path);images.append(path)
 if i in [0,2]:p.get_pixmap(matrix=fitz.Matrix(1.2,1.2)).save(qa/f'detail-{i+1}.png')
assert not outside and '\ufffd' not in text
flat=''.join(text.split())
for item in record['records']:assert item['ID'] in flat,item['ID']
assert '出口极轴及生产输入量纲核查' in flat and '19条完整完成' in flat
assert '0.0359' in flat and '18.42%已撤回' in flat
w,h=290,440
sheet=Image.new('RGB',(w*3,((len(images)+2)//3)*h),'#ddd');draw=ImageDraw.Draw(sheet)
for i,path in enumerate(images):
 im=Image.open(path).convert('RGB');im.thumbnail((w-10,h-30));sheet.paste(im,(i%3*w+(w-im.width)//2,i//3*h+24));draw.text((i%3*w+10,i//3*h+5),str(i+1),fill='black')
sheet.save(qa/'contact.png')
target=R/'output/pdf/已完成审稿意见逐条回复_中文.pdf';shutil.copy2(source,target)
checks=dict(pages=len(doc),off_page_text=outside,missing_glyphs=False,
 pdf_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
 source_tex_sha256=hashlib.sha256((R/'revision/completed_responses_cn.tex').read_bytes()).hexdigest(),
 complete_replies=19,partial_updates=10,major_holds=2,visual_review_status='AWAITING_VISUAL_REVIEW')
(R/'revision/completed_responses_cn_pdf_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(checks,ensure_ascii=False,indent=2))
