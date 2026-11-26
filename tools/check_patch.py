from pathlib import Path
import json,subprocess,shutil,hashlib,sys
root=Path(__file__).resolve().parents[1];v4=root.parents[1]
manifest=json.loads((root/(sys.argv[1] if len(sys.argv)>1 else 'repair_manifest.json')).read_text(encoding='utf-8'))
base=root.parent/'LASTFit_dd59ee8e59a3_baseline'
target=v4/'tmp/gcl_patch_verification'
count=1
while target.exists():
    count+=1;target=v4/f'tmp/gcl_patch_verification_{count}'
target.mkdir(parents=True,exist_ok=False)
for item in manifest['changes']:
    if item['status']=='modified':
        p=target/item['path'];p.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(base/item['path'],p)
result=subprocess.run(['git','-c','core.autocrlf=false','apply','--check',str(root/'repair_vs_dd59.patch')],cwd=target,capture_output=True,text=True,encoding='utf-8',errors='replace')
record=dict(check_exit=result.returncode,stderr=result.stderr,target=str(target),git_options=['-c','core.autocrlf=false','apply','--whitespace=nowarn'])
if result.returncode==0:
    applied=subprocess.run(['git','-c','core.autocrlf=false','apply','--whitespace=nowarn',str(root/'repair_vs_dd59.patch')],cwd=target,capture_output=True,text=True,encoding='utf-8',errors='replace')
    record['apply_exit']=applied.returncode;record['apply_stderr']=applied.stderr
    record['all_changed_file_hashes_match']=all(hashlib.sha256((target/i['path']).read_bytes()).hexdigest()==i['sha256'] for i in manifest['changes'])
record['status']='PASS' if record.get('apply_exit')==0 and record.get('all_changed_file_hashes_match') else 'FAIL'
(root/(sys.argv[2] if len(sys.argv)>2 else 'patch_verification.json')).write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(record,ensure_ascii=True))
if record['status']!='PASS':raise SystemExit(1)
