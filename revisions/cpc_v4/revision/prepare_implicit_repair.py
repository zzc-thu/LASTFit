from pathlib import Path
import hashlib,json,shutil
R=Path(__file__).resolve().parents[1]
src=R/'code/LASTFit_gcl_repair'; dst=R/'code/LASTFit_implicit_repair'
assert not dst.exists(), 'Refuse to overwrite an independent repair tree'
manifest=json.loads((src/'repair_manifest.json').read_text(encoding='utf-8'))
for item in manifest['changes']:
    assert hashlib.sha256((src/item['path']).read_bytes()).hexdigest()==item['sha256'],item['path']
dst.mkdir()
for name in ['src','tests','tools']:
    shutil.copytree(src/name,dst/name)
for name in ['LICENSE','README.md','GCL_ALGORITHM.md']:
    shutil.copy2(src/name,dst/name)
parent={str(p.relative_to(src)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in src.rglob('*') if p.is_file() and p.parts[len(src.parts)] in ['src','tests','tools']}
(dst/'parent_revision.json').write_text(json.dumps(dict(baseline=manifest['baseline'],parent='LASTFit_gcl_repair',parent_source_hashes=parent,scope='Implicit adapter and Krylov correctness; primal/GCL/AD algebra unchanged; frequency frozen'),ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copytree(src/'build_gcl',dst/'build_implicit')
(dst/'build_implicit/inherited_objects.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (src/'build_gcl').iterdir() if p.is_file() and p.suffix in ['.obj','.mod']},indent=2),encoding='utf-8')
print('Independent implicit worktree prepared and parent changes verified.')
