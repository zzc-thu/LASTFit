"""Apply only the approved temperature-figure revision to the current manuscript."""
from pathlib import Path
import sys,re,json,csv,hashlib,shutil,difflib,html
from datetime import datetime,timezone,timedelta
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
from prepare_gcl_manuscript import clean,argument
from render_lexical_revision import units,red

D=R/'revision'
H=D/'history/pre_approved_figure_20261126'
P=R/'output/Revision_20261126_Approved_Figure'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def marked_words(old,new):
    a,b=units(old),units(new);parts=[]
    for tag,i,j,k,l in difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes():
        parts.extend(b[k:l] if tag=='equal' else [red(v) for v in b[k:l]])
    return ''.join(parts)

def figure(text,label):
    return next(m for m in re.finditer(r'\\begin\{figure\}.*?\\end\{figure\}',text,re.S) if r'\label{'+label+'}' in m[0])

def revision_html(old,new):
    # Textual TeX diff only: command arguments are split so retained caption
    # words remain unmarked even when a whole figure block has changed.
    def toks(s):return re.findall(r"\\[A-Za-z]+|[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*|\s+|.",s,re.S)
    left=[];right=[]
    aa=old.split(r'\begin{document}',1)[1].splitlines(keepends=True)
    bb=new.split(r'\begin{document}',1)[1].splitlines(keepends=True)
    for tag,i,j,k,l in difflib.SequenceMatcher(None,aa,bb,autojunk=False).get_opcodes():
        a,b=''.join(aa[i:j]),''.join(bb[k:l])
        if tag=='equal':left.append(html.escape(a));right.append(html.escape(b));continue
        x,y=toks(a),toks(b)
        for state,a0,a1,b0,b1 in difflib.SequenceMatcher(None,x,y,autojunk=False).get_opcodes():
            gone=html.escape(''.join(x[a0:a1]));added=html.escape(''.join(y[b0:b1]))
            if state=='equal':left.append(gone);right.append(added)
            else:
                if state in ['replace','delete']:left.append('<del>'+gone+'</del>')
                if state in ['replace','insert']:right.append('<ins>'+added+'</ins>')
    return '''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>相对v3的逐词修订</title><style>body{font:15px/1.5 "Microsoft YaHei",sans-serif;margin:22px}.cols{display:grid;grid-template-columns:1fr 1fr;gap:20px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:12px/1.55 Consolas,monospace;background:#f7f7f7;padding:12px}ins{color:#c00000;text-decoration:none}del{color:#c00000;text-decoration:line-through}</style><h1>相对v3的完整逐词修订对照</h1><p>左为v3，删除用红色删除线；右为当前v4，仅新增和替换内容标红。图4(c)已采用作者确认的三组温度等值线。推断重建段的说明已同步正文和图注；旧频率、采样和FFT未修改。</p><div class="cols"><pre>'''+''.join(left)+'</pre><pre>'+''.join(right)+'</pre></div></html>'

def main():
    assert not (D/'approved_figure_manuscript_changes.json').exists(),'Already applied; do not rebuild the current manuscript.'
    H.mkdir(parents=True,exist_ok=True);P.mkdir(parents=True,exist_ok=True)
    for rel in ['cpc_new_CPCstyle_CPC_v4.tex','revision/reviewer_progress.json','revision/review_items.json',
                'revision/逐字修订对照.html','revision/delivery_manifest.json','revision/已完成审稿意见逐条回复_中文.md',
                'revision/completed_responses_cn.json','revision/temperature_figure_current_preview.json']:
        p=R/rel
        if p.exists():
            target=H/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,target)
    tex=R/'cpc_new_CPCstyle_CPC_v4.tex';oldmarked=tex.read_text(encoding='utf8');oldclean=clean(oldmarked)
    accepted=R/'results/temperature_wall_intrusion_repaired/checks.json'
    a=json.loads(accepted.read_text(encoding='utf8'))
    assert a['status']=='PASS_FLUID_DOMAIN_AND_DISCLOSED_PREFIX_RECONSTRUCTION_PREVIEW_ONLY'
    assert a['all_32_reference_paths_outside_solid'] and a['old_faulty_dataset_rejected_by_render_guard']
    for rel,value in a['export_sha256'].items():assert sha(R/rel)==value
    frozen={str(p.relative_to(R)):sha(p) for p in (R/'Figure').iterdir() if p.is_file()}
    frozen['results/available_restart_audit/circular_cylinder_midspan.npz']=sha(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
    frozen['inputs/historical_hifire_series.json']=sha(R/'inputs/historical_hifire_series.json')
    baseline=(R/'review/cpc_new_CPCstyle_CPC_v3_baseline.tex').read_text(encoding='utf8')
    label='fig:cylinder_compare';fm=figure(oldmarked,label);fc=figure(oldclean,label);fb=figure(baseline,label)
    oldfig=fm[0];newfig=fc[0]
    newfig=newfig.replace('figures_new/short_completion/cylinder_temperature_fullfield.pdf',
        'figures_new/short_completion/cylinder_temperature_threeway_wall_intrusion_repaired.pdf')
    capstart=newfig.index(r'\caption{')+len(r'\caption')
    oldcap,capend=argument(newfig,capstart)
    bstart=fb[0].index(r'\caption{')+len(r'\caption');basecap,_=argument(fb[0],bstart)
    newcap=r'''Steady hypersonic viscous flow over a circular cylinder: (a) wall pressure coefficient compared with \citet{Zhong98}; (b) normalized wall heat-transfer distribution compared with the spectral result and experimental symbols reproduced in Figure~8 of \citet{Kopriva94}; (c) temperature contours at $T/T_\infty=4.25,4.50,\ldots,7.50$. Red solid lines show the released field. Blue dashed and green dash-dotted lines show the spectral and fifth-order results reproduced in the upper and lower halves of Figure~16 in \citet{Zhong98}, respectively. Each source half is calibrated independently. Reconstructed near-wall, label and outlet portions are visual guides and do not provide independent quantitative comparison data.'''
    newfig=newfig[:capstart+1]+marked_words(basecap,newcap)+newfig[capend-1:]
    marked=oldmarked[:fm.start()]+newfig+oldmarked[fm.end():]
    oldpara=next(line for line in marked.splitlines() if clean(line).startswith('The temperature comparison in Figure'))
    paragraphs=[
        r'''The temperature comparison in Figure~\ref{fig:cylinder_compare}(c) uses all fourteen levels shown in Figure~16 of \citet{Zhong98}. The upper-half spectral result, attributed there to Kopriva, and the lower-half fifth-order result are digitized separately. Each half uses an independent affine calibration from resolved wall and outlet stroke centres and the stagnation axis. The wall-stroke-centre RMS deviations are $0.46$ and $0.38$ source pixel, respectively. The plotted window is $-0.54\le(x-x_n)/R\le1.00$ and $-2.70\le y/R\le0$, with equal axis scaling. The computed contours use sixteen-fold bilinear cell subdivision while retaining the original $101\times61$ mid-span nodal values exactly. This subdivision refines the contour display without changing the computed solution.''',
        r'''Printed-label gaps and short scan interruptions are bridged using neighbouring reference segments. For obscured lower-half near-wall portions at $T/T_\infty=6.00$--$6.75$, the corresponding upper-half shape is continued with a displacement estimated from readable lower-half overlap. Each $5.50$ near-wall continuation instead uses its own source's $5.75$ contour and a gap ratio measured from clear $5.50$ strokes. A reconstructed outlet-head tangent is taken normal to the outlet where the frame obscures its direction. These reconstructed portions are visual guides, not independent measurements, and are excluded from quantitative accuracy assessment. Every reference contour is checked to remain outside the cylinder; no reference isotherm is aligned to the present solution.''',
        r'''The released field gives a stagnation shock stand-off distance $\Delta/R=0.4855$. The contour comparison assesses thermal-field shape qualitatively; it does not supply a temperature-field norm or an experimental uncertainty estimate.'''
    ]
    replacement='\n\n'.join(marked_words('',p) for p in paragraphs)
    assert marked.count(oldpara)==1;marked=marked.replace(oldpara,replacement,1)
    newclean=clean(marked)
    assert newclean.count('$0.147\\%$')==oldclean.count('$0.147\\%$')==2
    frequency=next(p for p in oldclean.split('\n\n') if 'The plotted output time is the file-order coordinate' in p)
    assert frequency in newclean
    assert 'Merged source bands remain gaps' not in newclean and 'and is excluded.' not in newclean
    for rel,value in frozen.items():assert sha(R/rel)==value
    tex.write_text(marked,encoding='utf8')
    (D/'manuscript_approved_figure_clean.tex').write_text(newclean,encoding='utf8')
    (D/'逐字修订对照.html').write_text(revision_html(baseline,newclean),encoding='utf8')
    progress=json.loads((D/'reviewer_progress.json').read_text(encoding='utf8'))
    item=next(x for x in progress['entries'] if x['ID']=='R1.9b')
    item['completed'][2]='图4(c)更新为作者确认的三组对比：本文、上半幅Kopriva谱方法及下半幅Zhong五阶结果；各源图分别按自身壁面/出口中心和驻点轴标定，共用4.25至7.50的14级温度及统一空间范围。近壁5.50级端点外推越界已修正，全部32参考分支通过流体域检查。正文及图注明确遮挡重建段仅作示意，不作独立定量验证；红色计算节点、原壁压和0.147%结果未改。'
    item['completed'].append('补正两幅参考图最低4.25级的激波侧描线；用16倍双线性单元细分改进计算等值线显示，原101×61平面节点值逐值不变。')
    item['evidence']='results/temperature_wall_intrusion_repaired/checks.json; results/temperature_two_local_regions/checks.json; results/primary_reference_comparisons/analysis.json'
    minor=next(x for x in progress['entries'] if x['ID']=='R1.M09')
    minor['completed'][0]='锥体壁压图已有真实数值色标；圆柱图4(c)的三组等值线统一采用4.25至7.50、间隔0.25的14级温度，同一空间范围及一致线型含义；重建段的定性用途已在正文与图注说明。'
    progress.update(updated=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec='seconds'),
        approved_temperature_figure='figures_new/short_completion/cylinder_temperature_threeway_wall_intrusion_repaired.pdf',
        current_manuscript_pdf='output/pdf/manuscript_v4_approved_figure_revision.pdf',
        readiness='Working revision;19 complete,10 partial,2 principal long-computation holds',
        production_runs_launched=False)
    (D/'reviewer_progress.json').write_text(json.dumps(progress,ensure_ascii=False,indent=2),encoding='utf8')
    book=json.loads((D/'review_items.json').read_text(encoding='utf8'))
    quotes={x['ID']:x['原文'] for x in book['items']}
    qhash=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
    assert qhash=='60b55813e3b845a8d2de61ecdf6e8570c5541e28f524fd5282a2f9873eb7529c'
    lookup={x['ID']:x for x in progress['entries']};names=dict(complete='已完整完成',partial='部分完成',long_compute_hold='主要待长算')
    for x in book['items']:
        v=lookup[x['ID']];x['当前状态']=names[v['state']]+'。'+'；'.join('已完成：'+s for s in v['completed'])+'；'+'；'.join('未完成：'+s for s in v['remaining'])
        x['已完成证据']=v['evidence']
    book.update(current_PDF=progress['current_manuscript_pdf'],progress_counts=progress['counts'],current_temperature_figure=progress['approved_temperature_figure'])
    (D/'review_items.json').write_text(json.dumps(book,ensure_ascii=False,indent=2),encoding='utf8')
    keys=list(dict.fromkeys(k for x in book['items'] for k in x))
    with (D/'审稿意见逐条任务表.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(book['items'])
    record=dict(updated=progress['updated'],author_approved_figure=progress['approved_temperature_figure'],
        author_approved_figure_sha256=sha(R/progress['approved_temperature_figure']),
        figure_acceptance_check=str(accepted.relative_to(R)),figure_acceptance_check_sha256=sha(accepted),
        original_marked_sha256=hashlib.sha256(oldmarked.encode()).hexdigest(),marked_sha256=sha(tex),
        current_clean_view='revision/manuscript_approved_figure_clean.tex',original_quote_sha256=qhash,
        changes=[dict(kind='figure_caption',old=oldcap,new=newcap),dict(kind='temperature_results',old=clean(oldpara),new='\n\n'.join(paragraphs))],
        unchanged_research_inputs_sha256=frozen,review_counts=progress['counts'],production_runs_launched=False,
        long_cases_started=False,frequency_frames_fft_changed=False,word_level_markup=True)
    (D/'approved_figure_manuscript_changes.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    (D/'approved_figure_caption_english.txt').write_text(newcap,encoding='utf8')
    print(json.dumps(dict(marked_sha256=record['marked_sha256'],figure=record['author_approved_figure'],quotes=qhash,review_counts=progress['counts']),ensure_ascii=False))

if __name__=='__main__':main()
