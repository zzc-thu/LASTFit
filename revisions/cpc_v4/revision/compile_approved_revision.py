"""Sequential XeLaTeX builds; use isolated output directories and retain logs."""
from pathlib import Path
import subprocess,sys,json,hashlib
R=Path(__file__).resolve().parents[1]
LATEX=Path('F:/texlive/2023/bin/windows/xelatex.exe')

def build(source,job,passes=3):
    folder=R/'tmp/approved_figure_20261126'/job
    folder.mkdir(parents=True,exist_ok=True)
    before=hashlib.sha256((R/source).read_bytes()).hexdigest()
    for n in range(1,passes+1):
        log=folder/f'pass-{n}.txt'
        with log.open('w',encoding='utf8') as f:
            p=subprocess.run([str(LATEX),'-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder',
                '-output-directory='+str(folder),'-jobname='+job,str(R/source)],cwd=R,stdout=f,stderr=subprocess.STDOUT)
        if p.returncode:
            print(log.read_text(encoding='utf8',errors='replace')[-7000:]);raise SystemExit(p.returncode)
        print(job,'pass',n,'completed',flush=True)
    assert hashlib.sha256((R/source).read_bytes()).hexdigest()==before,'Source changed during compilation'
    print(str(folder/(job+'.pdf')),flush=True)

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='manuscript':build('cpc_new_CPCstyle_CPC_v4.tex','manuscript_v4_approved_figure')
    elif mode=='responses':
        build('revision/responses_approved_figure_cn.tex','responses_approved_figure_cn',2)
        build('revision/completed_responses_cn.tex','completed_responses_cn',2)
        build('revision/reviewer_progress.tex','reviewer_progress',2)
    else:raise SystemExit('Use manuscript or responses')
