"""Recheck frozen inputs after C02; no mutation outside C02 evidence."""
from pathlib import Path
import hashlib,json,tarfile
root=Path(__file__).resolve().parents[3]
c02=root/'results/C02'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checked=0
with tarfile.open(root/'code/LASTFit_dd59ee8e59a3_baseline.tar') as archive:
    for member in archive.getmembers():
        if not member.isfile():continue
        actual=root/'code/LASTFit_dd59ee8e59a3_baseline'/member.name
        expected=hashlib.sha256(archive.extractfile(member).read()).hexdigest()
        assert sha(actual)==expected,(member.name,'baseline changed')
        checked+=1
assert checked==389
repair=root/'code/LASTFit_repair'
manifest=json.loads((repair/'repair_manifest.json').read_text(encoding='utf-8-sig'))
for item in manifest['changes']:
    assert sha(repair/item['path'])==item['sha256'],item['path']
objects={}
for p in (c02/'build').glob('*.obj'):
    original=repair/'build_repaired'/p.name
    if original.exists():
        assert sha(p)==sha(original),p.name
        objects[p.name]=sha(p)
assert len(objects)==39,len(objects)
delivery=json.loads((root/'revision/delivery_manifest.json').read_text(encoding='utf-8-sig'))
for filename,key in [('cpc_new_CPCstyle_CPC_v4.tex','tex_sha256'),
                     ('output/pdf/manuscript_v4_text_revision.pdf','pdf_sha256')]:
    assert sha(root/filename)==delivery[key],filename
exe=repair/'build_repaired/SFSolver.exe'
assert sha(exe)=='938e66c74b0eca78f3ee253bc3b3a662dcc2f68f1fc1f4016f37268c8452f2ca'
protocol=json.loads((c02/'protocol.json').read_text(encoding='utf-8-sig'))
assert sha(root/protocol['production_source'])==protocol['source_sha256']
result=dict(status='PASS',baseline_files=checked,repair_changed_files_checked=len(manifest['changes']),
            shared_object_files=objects,production_exe_sha256=sha(exe),
            tex_sha256=delivery['tex_sha256'],pdf_sha256=delivery['pdf_sha256'],
            C02_executable_sha256=sha(c02/'build/native_gcl.exe'),
            Cartesian_control_executable_sha256=sha(c02/'build/native_gcl_control.exe'))
(c02/'delivery_verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='shared_object_files'}))
