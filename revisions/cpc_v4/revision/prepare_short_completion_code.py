from pathlib import Path
import json,shutil,hashlib,tarfile
R=Path(__file__).resolve().parents[1]
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((R/'code/baseline_lock.json').read_text(encoding='utf-8'))
base=R/'code/LASTFit_dd59ee8e59a3_baseline';parent=R/'code/LASTFit_implicit_repair'
assert len(lock['files'])==389 and all(h(base/x['path'])==x['sha256'] for x in lock['files'])
repo=R/'code/LASTFit_portability_repair';assert not repo.exists()
shutil.copytree(base,repo)
for sub in ['src','tests','tools']:shutil.copytree(parent/sub,repo/sub,dirs_exist_ok=True)
before={p.relative_to(repo).as_posix():h(p) for p in (repo/'src').glob('*') if p.is_file()}
read=repo/'src/Read_Para.f90';b=read.read_bytes();nl=b'\r\n' if b'\r\n' in b else b'\n'
assert b.count(b'  implicit none')==1
b=b.replace(b'  implicit none',b'  use mpi, only: MPI_Bcast'+nl+b'  implicit none',1)
b=b.replace(b'  if( MyId == 0 ) then',b'  Int_parameters=0_ik'+nl+b'  Real_parameters=0.0_rk'+nl+nl+b'  if( MyId == 0 ) then',1)
read.write_bytes(b)
mk=repo/'src/Makefile';lines=mk.read_bytes().splitlines(keepends=True)
i=next(i for i,x in enumerate(lines) if x.startswith(b'main.o:'));j=i;line=lines[i].rstrip(b'\r\n')
while line.rstrip().endswith(b'\\'):
    j+=1;line=line.rstrip()[:-1]+b' '+lines[j].strip()
mk.write_bytes(b''.join(lines[:i]+[line+nl]+lines[j+1:]))
changed=[p.relative_to(repo).as_posix() for p in (repo/'src').glob('*') if p.is_file() and h(p)!=before[p.relative_to(repo).as_posix()]]
assert set(changed)=={'src/Read_Para.f90','src/Makefile'}
(repo/'portability_parent.json').write_text(json.dumps(dict(baseline=lock['commit'],baseline_files_verified=389,
  construction='Unmodified dd59 snapshot, then exact accepted implicit/time repair source overlay, then the two listed build/input-interface changes',
  parent='LASTFit_implicit_repair',parent_src_sha256=before,changes=changed,nonlinear_primal_and_AD_algebra_changed=False,
  Linux_native_build_verified=False),ensure_ascii=False,indent=2),encoding='utf-8')
hist=R/'revision/history/pre_short_completion_01';hist.mkdir(parents=True)
for name in ['cpc_new_CPCstyle_CPC_v4.tex','revision/manuscript_pointwise_clean.tex','revision/逐字修订对照.html',
             'revision/reviewer_progress.json','revision/review_items.json','revision/delivery_manifest.json','README.md']:
    shutil.copy2(R/name,hist/Path(name).name)
dest=R/'tools/gnu_make_source';assert not dest.exists();dest.mkdir()
with tarfile.open(R/'tools/downloads/make-4.4.1.tar.gz') as t:
    for member in t.getmembers():
        p=Path(member.name)
        assert not p.is_absolute() and '..' not in p.parts and not member.issym() and not member.islnk()
    t.extractall(dest,filter='data')
print('Isolated portability source and local GNU make source prepared; no production run.')
