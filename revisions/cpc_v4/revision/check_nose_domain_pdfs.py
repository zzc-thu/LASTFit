"""Read-only PDF/source checks plus rendered pages for human layout review."""
from pathlib import Path
import sys,json,re,hashlib
R=Path(__file__).resolve().parents[1];T=R/'tmp/nose_domain_revision_20261126'
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
from PIL import Image,ImageDraw
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 jobs=['manuscript_v4_nose_domain_revision','responses_nose_domain_cn','completed_responses_cn','reviewer_progress'];out={}
 for job in jobs:
  p=T/job/(job+'.pdf');doc=fitz.open(p);log=p.with_suffix('.log').read_text(encoding='utf8',errors='replace')
  for bad in ['Missing character:','There were undefined references','undefined on input line','Float too large for page','Overfull \\vbox','Rerun to get cross-references right']:
   assert bad not in log,(job,bad)
  outside=[]
  for n,page in enumerate(doc):
   for b in page.get_text('blocks'):
    if len(b)>4 and str(b[4]).strip() and (b[0]<-1 or b[1]<-1 or b[2]>page.rect.width+1 or b[3]>page.rect.height+1):outside.append(n+1)
  assert not outside,(job,outside)
  od=T/'qa'/job;od.mkdir(parents=True,exist_ok=True);thumbs=[]
  for n,page in enumerate(doc):
   pix=page.get_pixmap(matrix=fitz.Matrix(.42,.42),alpha=False);im=Image.frombytes('RGB',[pix.width,pix.height],pix.samples)
   tile=Image.new('RGB',(270,375),'#ddd');im.thumbnail((260,350));tile.paste(im,((270-im.width)//2,18));ImageDraw.Draw(tile).text((8,2),str(n+1),fill='black');thumbs.append(tile)
  for start in range(0,len(thumbs),20):
   sheet=Image.new('RGB',(270*5,375*4),'white')
   for k,tile in enumerate(thumbs[start:start+20]):sheet.paste(tile,((k%5)*270,(k//5)*375))
   sheet.save(od/f'contact-{start//20+1}.png')
  target=[20,26,27,28,29,37] if job.startswith('manuscript') else [0,min(6,len(doc)-1),len(doc)-1]
  for n in target:
   if n<len(doc):doc[n].get_pixmap(matrix=fitz.Matrix(1.45,1.45),alpha=False).save(od/f'page-{n+1}.png')
  txt='\n'.join(page.get_text() for page in doc);(od/'text.txt').write_text(txt,encoding='utf8')
  out[job]=dict(pdf=p.relative_to(R).as_posix(),sha256=sha(p),pages=len(doc),offpage_blocks=outside,critical_latex_warnings=[],visual_review_status='pending',contact_folder=od.relative_to(R).as_posix())
  doc.close()
 change=json.loads((R/'revision/nose_domain_manuscript_changes.json').read_text(encoding='utf8'))
 # The writer recorded unchanged scientific assets; verify every recorded path now.
 for key in ['frozen_assets','original_figures','protected_assets','original_Figure_and_frozen_inputs_sha256']:
  if key in change:
   for path,value in change[key].items():
    expected=value.get('sha256') if isinstance(value,dict) else value
    assert sha(R/path)==expected,path
 out['manuscript_tex_sha256']=sha(R/'cpc_new_CPCstyle_CPC_v4.tex')
 (R/'revision/nose_domain_pdf_checks.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
 print(json.dumps({k:v['pages'] for k,v in out.items() if isinstance(v,dict)},ensure_ascii=False))
if __name__=='__main__':main()
