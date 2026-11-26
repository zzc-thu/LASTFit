from pathlib import Path
import hashlib,json,difflib
root=Path(__file__).resolve().parents[1];base=root.parent/'LASTFit_dd59ee8e59a3_baseline'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
changes=[];patch=[]
for p in sorted((root/'src').rglob('*')):
 if not p.is_file() or (p.suffix!='.f90' and p.name!='Makefile'):continue
 rel=p.relative_to(root);old=base/rel
 if old.exists() and sha(old)==sha(p):continue
 before=old.read_bytes().splitlines(True) if old.exists() else []
 after=p.read_bytes().splitlines(True)
 for line in difflib.diff_bytes(difflib.unified_diff,before,after,fromfile=('a/'+rel.as_posix() if old.exists() else '/dev/null').encode(),tofile=('b/'+rel.as_posix()).encode(),n=3):
  patch.append(line if line.endswith(b'\n') else line+b'\n\\ No newline at end of file\n')
 changes.append(dict(path=rel.as_posix(),status='modified' if old.exists() else 'added',sha256=sha(p)))
(root/'repair_vs_dd59.patch').write_bytes(b''.join(patch))
(root/'patch_inputs.json').write_text(json.dumps(dict(changes=changes,validation='Patch preparation only; acceptance is recorded separately.'),indent=2),encoding='utf-8')
print(json.dumps(dict(changed_source_files=len(changes),patch_bytes=(root/'repair_vs_dd59.patch').stat().st_size)))
