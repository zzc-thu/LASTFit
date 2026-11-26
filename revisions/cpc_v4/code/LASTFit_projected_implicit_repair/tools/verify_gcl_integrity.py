"""Recheck provenance, frozen parent/source, build copies and manuscript inputs."""
from pathlib import Path
import json,hashlib,re
root=Path(__file__).resolve().parents[1];v4=root.parents[1]
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
base=v4/'code/LASTFit_dd59ee8e59a3_baseline';lock=j(v4/'code/baseline_lock.json')
assert all(sha(base/x['path'])==x['sha256'] for x in lock['files'])
parent=v4/'code/LASTFit_repair';pm=j(parent/'repair_manifest.json')
assert all(sha(parent/x['path'])==x['sha256'] for x in pm['changes'])
assert sha(parent/'build_repaired/SFSolver.exe')==pm['production_exe_sha256']
ad=j(root/'tools/ad_provenance.json')
assert all(sha(root/'src'/name)==value for name,value in ad['files'].items())
units=list(dict.fromkeys(re.findall(r'^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)',(root/'src/Makefile').read_text(encoding='utf-8'),re.M)))
assert units and 'Shared_GCL.f90' in units and 'Shared_GCL_d.f90' in units
assert not any('CompleteFlux' in name or name=='LNS_shockBC.f90' for name in units)
obj={}
for name in units:
 path=root/'build_gcl'/name.replace('.f90','.obj');obj[path.name]=sha(path)
 for folder in [root/'build_taylor',root/'build_taylor_resolved',root/'build_cfl',v4/'results/C02_repair/build']:
  if name=='main.f90':continue
  assert sha(folder/path.name)==obj[path.name],(folder,path.name)
delivery=j(v4/'revision/delivery_manifest.json')
assert sha(v4/'cpc_new_CPCstyle_CPC_v4.tex')==delivery['tex_sha256']
assert sha(v4/'output/pdf/manuscript_v4_text_revision.pdf')==delivery['pdf_sha256']
figures=j(v4/'revision/baseline_manifest.json')['copied_files'];count=0
for x in figures:
 if x['target'].startswith('Figure'):
  assert sha(v4/x['target'])==x['sha256'];count+=1
assert count==23
freq=[]
for p in [base/'src/Config.cfg',base/'src/Read_Para.f90',*(base/'src/Config_Cases').rglob('*')]:
 if p.is_file():
  rel=p.relative_to(base);assert sha(root/rel)==sha(p);freq.append(str(rel))
protocol=j(v4/'results/C02_repair/protocol.json')
assert sha(v4/protocol['production_source'])==protocol['source_sha256']
result=dict(status='PASS',baseline_files_checked=len(lock['files']),parent_C01_files_checked=len(pm['changes']),
            production_exe_sha256=sha(root/'build_gcl/SFSolver.exe'),
            active_source_hashes={n:sha(root/'src'/n) for n in units},
            production_object_hashes=obj,common_object_copies_match=True,
            test_fixture_hashes={p.name:sha(p) for p in (root/'tests').glob('*.f90')},
            AD_source_hashes_match=True,scientific_figures_checked=count,
            frequency_inputs_unchanged=freq,tex_sha256=delivery['tex_sha256'],pdf_sha256=delivery['pdf_sha256'])
(root/'integrity_verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='PASS',baseline_files=len(lock['files']),active_sources=len(units),shared_objects=len(units)-1,figures=count,AD_provenance='MATCH',paper='UNCHANGED')))
