from pathlib import Path
import subprocess,json,re,hashlib
root=Path(__file__).resolve().parents[1]
roots=[Path(r'F:\3D_SF'),Path(r'I:\E_backup_20260923\code\SF_3D'),root.parent,Path(r'I:\Result\Un_Hifire_fine')]
paths=set();errors=[]
for folder in roots:
    if not folder.exists():continue
    r=subprocess.run(['rg','--files',str(folder),'-g','*.cfg','-g','!**/python_packages/**','-g','!**/cpc_v4/**','-g','!**/.git/**'],capture_output=True,text=True,encoding='utf-8',errors='replace')
    paths.update(r.stdout.splitlines())
    if r.stderr:errors.append(r.stderr)
def parse(p):
    txt='\n'.join(x.split('!')[0] for x in p.read_text(encoding='utf-8-sig',errors='replace').splitlines());out={}
    for m in re.finditer(r'\b(\w+)\s*=\s*([+\-\d.]+(?:[deDE][+\-]?\d+)?)',txt):
        try:out[m[1].lower()]=float(m[2].replace('d','e').replace('D','e'))
        except ValueError:pass
    return out
matches=[]
for name in sorted(paths):
    p=Path(name)
    if not p.exists():continue
    c=parse(p)
    hf=c.get('mach_ref')==6 and c.get('k_infty')==3700
    para=c.get('mach_ref')==15 and c.get('nx')==181
    if hf or para:matches.append(dict(path=name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),settings=c,classification='HIFiRE k3700 candidate' if hf else '181-point parabola candidate'))
repo=root.parent/'LASTFit'
remote=subprocess.check_output(['git','ls-remote','origin','refs/heads/main','refs/heads/organize-example-cases'],cwd=repo,text=True)
git_paths=subprocess.check_output(['git','log','--all','--name-only','--format=','--','*.cfg'],cwd=repo,text=True)
gitpaths=sorted(set(x for x in git_paths.splitlines() if x.strip()))
record=dict(search_roots=[str(x) for x in roots],configs_scanned=len(paths),matches=matches,errors=errors,remote_refs=remote.splitlines(),git_historical_config_paths=gitpaths,code_modification_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',note='Other versions are evidence of historical settings only, never a source-code repair baseline. Remote heads were read without changing the external checkout.')
(root/'inputs/local_and_git_config_search.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(configs_scanned=len(paths),matches=[dict(path=x['path'],grid=[x['settings'].get(k) for k in ['nx','ny','nz']],epsilon=x['settings'].get('epsilon')) for x in matches],git_config_paths=len(gitpaths)),ensure_ascii=False))
