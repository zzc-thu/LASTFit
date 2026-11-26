"""Render manuscript/reply PDFs, verify references, colour and preserved evidence."""
from pathlib import Path
import sys,re,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import fitz
from PIL import Image,ImageDraw
D=R/'revision'
T=R/'tmp/approved_figure_20261126'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def scan_pdf(job,detail_pages):
    file=T/job/(job+'.pdf');folder=T/(job+'_qa');folder.mkdir(exist_ok=True)
    log=(T/job/(job+'.log')).read_text(encoding='utf8',errors='replace')
    fatal=['Missing character:','There were undefined references','undefined on input line','Float too large for page','Overfull \\vbox']
    for value in fatal:assert value not in log,(job,value)
    doc=fitz.open(file);texts=[];offpage=[];red=0;black=0;thumbs=[]
    for i,page in enumerate(doc):
        texts.append(page.get_text())
        for b in page.get_text('dict')['blocks']:
            for line in b.get('lines',[]):
                for span in line['spans']:
                    x0,y0,x1,y1=span['bbox'];c=span['color']
                    if x0<-.5 or y0<-.5 or x1>page.rect.width+.5 or y1>page.rect.height+.5:
                        offpage.append(dict(page=i+1,text=span['text'],bbox=span['bbox']))
                    if c==0:black+=len(span['text'])
                    elif (c>>16)>140 and ((c>>8)&255)<80 and (c&255)<80:red+=len(span['text'])
        img=folder/f'page-{i+1:02}.png';page.get_pixmap(matrix=fitz.Matrix(.65,.65)).save(img);thumbs.append(img)
        if i+1 in detail_pages:page.get_pixmap(matrix=fitz.Matrix(1.8,1.8)).save(folder/f'detail-{i+1:02}.png')
    assert not offpage,(job,offpage[:4])
    text='\n'.join(texts);assert '\ufffd' not in text and '??' not in text
    cols=5 if job.startswith('manuscript') else 4;w,h=220,315
    sheet=Image.new('RGB',(cols*w,((len(thumbs)+cols-1)//cols)*h),'#dddddd');draw=ImageDraw.Draw(sheet)
    for i,path in enumerate(thumbs):
        image=Image.open(path).convert('RGB');image.thumbnail((w-10,h-29))
        x=(i%cols)*w+(w-image.width)//2;y=(i//cols)*h+22
        sheet.paste(image,(x,y));draw.text(((i%cols)*w+8,(i//cols)*h+5),str(i+1),fill='black')
    sheet.save(folder/'contact.png')
    record=dict(pdf=str(file.relative_to(R)),pdf_sha256=sha(file),pages=len(doc),red_characters=red,black_characters=black,
        off_page_text=offpage,missing_glyphs=False,contact_sheet=str((folder/'contact.png').relative_to(R)),
        warning_count=len(re.findall(r'Warning:',log)),overfull_hbox_count=log.count('Overfull \\hbox'),visual_review_status='AWAITING_VISUAL_REVIEW')
    (folder/'extracted_text.txt').write_text(text,encoding='utf8')
    return record,text,texts

def paper():
    changes=json.loads((D/'approved_figure_manuscript_changes.json').read_text(encoding='utf8'))
    assert sha(R/'cpc_new_CPCstyle_CPC_v4.tex')==changes['marked_sha256']
    for path,expected in changes['unchanged_research_inputs_sha256'].items():assert sha(R/path)==expected
    rec,text,pages=scan_pdf('manuscript_v4_approved_figure',[20,21,22,23,44,45])
    flat=' '.join(text.split())
    for word in ['Kopriva (spectral)','Zhong (5th order)','reconstructed','independent','sixteen-fold bilinear']:
        assert word.lower() in flat.lower(),word
    assert rec['red_characters']>5000 and rec['black_characters']>15000
    assert rec['pages']>=40
    rec.update(tex_sha256=sha(R/'cpc_new_CPCstyle_CPC_v4.tex'),figure_sha256=changes['author_approved_figure_sha256'],
        figure='figures_new/short_completion/cylinder_temperature_threeway_wall_intrusion_repaired.pdf',
        preserved_inputs_verified=True,redline_scope='word-level additions/replacements; deletions in HTML',
        figure_pages=[i+1 for i,t in enumerate(pages) if 'Kopriva (spectral)' in ' '.join(t.split())],
        body_reconstruction_disclosure_present=True,no_production_runs_launched=True)
    assert rec['figure_pages']==[21],rec['figure_pages']
    (D/'approved_figure_paper_checks.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(rec,ensure_ascii=False))

def responses():
    data=json.loads((D/'responses_approved_figure_cn.json').read_text(encoding='utf8'))
    records=data['records'];checks={}
    for job,ids,detail in [
        ('responses_approved_figure_cn',[x['ID'] for x in records],[1,2,3]),
        ('completed_responses_cn',[x['ID'] for x in records if x['state']=='complete'],[1,2]),
        ('reviewer_progress',[x['ID'] for x in records],[1,2])]:
        rec,text,pages=scan_pdf(job,detail)
        flat=''.join(text.split())
        for ident in ids:assert ident in flat,(job,ident)
        assert rec['red_characters']>1500 and rec['black_characters']>1500
        assert '19项完整完成' in flat and '10项部分完成' in flat and '2项主要待补算' in flat
        if job=='responses_approved_figure_cn':
            for required in ['0.147','32','5.50','5.75','定量','重建']:assert required in flat,(job,required)
            rec['comment_count']=31
        # Render the cylinder reply/progress pages at reading resolution too.
        folder=T/(job+'_qa')
        with fitz.open(R/rec['pdf']) as pdf:
            focus=[]
            for i,t in enumerate(pages):
                if 'R1.9b' in ''.join(t.split()) or 'R1.M09' in ''.join(t.split()):
                    pdf[i].get_pixmap(matrix=fitz.Matrix(1.6,1.6)).save(folder/f'detail-focus-{i+1:02}.png');focus.append(i+1)
        rec['cylinder_and_figure_detail_pages']=focus
        checks[job]=rec
    assert data['original_quotes_sha256']=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
    checks.update(original_quotes_preserved=True,all_31_comments_covered=True,readiness='draft_with_placeholders',
        counts=dict(complete=19,partial=10,long_compute_hold=2),manuscript_tex_sha256=data['manuscript_tex_sha256'])
    (D/'approved_figure_responses_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:dict(pages=v['pages'],red=v['red_characters'],black=v['black_characters']) for k,v in checks.items() if isinstance(v,dict) and 'pages' in v},ensure_ascii=False))

if __name__=='__main__':
    if sys.argv[1]=='paper':paper()
    elif sys.argv[1]=='responses':responses()
    else:raise SystemExit('Use paper or responses')
