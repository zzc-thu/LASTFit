"""Compile frozen nose-domain manuscript and Chinese response sources."""
from pathlib import Path
import sys,hashlib,subprocess
R=Path(__file__).resolve().parents[1]
T=R/'tmp/nose_domain_revision_20261126';T.mkdir(exist_ok=True)
def build(source,job,passes):
 out=T/job;out.mkdir(exist_ok=True);p=R/source;before=hashlib.sha256(p.read_bytes()).hexdigest()
 for n in range(1,passes+1):
  with (out/f'pass-{n}.txt').open('w',encoding='utf8') as f:
   done=subprocess.run(['F:/texlive/2023/bin/windows/xelatex.exe','-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder','-output-directory='+str(out),'-jobname='+job,str(p)],cwd=R,stdout=f,stderr=subprocess.STDOUT)
  if done.returncode:raise RuntimeError((out/f'pass-{n}.txt').read_text(encoding='utf8',errors='replace')[-5000:])
  print(job,'pass',n,'completed',flush=True)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==before
if __name__=='__main__':
 if sys.argv[1]=='manuscript':build('cpc_new_CPCstyle_CPC_v4.tex','manuscript_v4_nose_domain_revision',3)
 elif sys.argv[1]=='responses':
  for name in ['responses_nose_domain_cn','completed_responses_cn','reviewer_progress']:build('revision/'+name+'.tex',name,2)
 else:raise SystemExit('Use manuscript or responses')
