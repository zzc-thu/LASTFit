"""Create a dd59-derived child; select independent implicit flow equations.

Raw nonlinear/AD routines and mathematical physical boundary projections stay
byte-identical. Only implicit row selection and its independent reference test
change. The parent source, binary, checkpoints and old evidence are retained.
"""
from pathlib import Path
import hashlib,json,shutil,difflib
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_portability_repair';C=R/'code/LASTFit_projected_implicit_repair'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 assert not C.exists(),'Preserve an existing repair child'
 C.mkdir()
 for top in ['src','tests','tools','docs']:
  if not (P/top).exists():continue
  for p in (P/top).rglob('*'):
   if p.is_file() and not p.name.endswith('~') and '__pycache__' not in p.parts:
    q=C/p.relative_to(P);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
 for name in ['README.md','LICENSE','portability_parent.json']:
  if (P/name).exists():shutil.copy2(P/name,C/name)
 # Frozen compiled dependencies: only the changed module and test drivers need
 # recompilation; no parent objects are written by the child build.
 for name in ['build_clean','build_optimized_R18']:
  (C/name).mkdir()
  for p in (P/name).iterdir():
   if p.is_file() and p.suffix.lower() in ['.obj','.mod','.exe','.lib']:shutil.copy2(p,C/name/p.name)
 f=C/'src/Module_Krylov.f90';old=f.read_text(encoding='utf8');text=old
 marker=' contains\n function norm_vec(x) result(value)'
 helper=''' contains
 logical function independent_flow_row(i,j) result(active)
 use MPI_Global,only:npx,npx0
 integer,intent(in)::i,j
 active=j>1.and.j<ny
 if(ModelType==1.and.npx==0.and.i==1)active=.false.
 if(Select_Scheme==1.and.npx==npx0-1.and.i==nx_local)active=.false.
 end function independent_flow_row

 function norm_vec(x) result(value)'''
 assert text.count(marker)==1;text=text.replace(marker,helper)
 line='   idx=idx+1;v_out(idx)=v_in(idx)/dt0-rd(l,i,j,k)'
 replacement='''   idx=idx+1;v_out(idx)=v_in(idx)/dt0
   ! Algebraic wall/extrapolation rows have no evolution equation. Keep an
   ! uncoupled identity row for their unused correction variables.
   if(independent_flow_row(i,j))v_out(idx)=v_out(idx)-rd(l,i,j,k)'''
 assert text.count(line)==1;text=text.replace(line,replacement)
 line='   idx=idx+1;b(idx)=dUcons0(l,i,j,k)'
 assert text.count(line)==1;text=text.replace(line,'''   idx=idx+1;b(idx)=0.d0
   if(independent_flow_row(i,j))b(idx)=dUcons0(l,i,j,k)''')
 f.write_text(text,encoding='utf8')
 # Independent physical-BC reference, rather than calling the new selector
 # from the test's expected AD action.
 f=C/'tests/native_implicit.f90';test=f.read_text(encoding='utf8')
 line='   idx=idx+1;expected(idx)=known(idx)/dt0-rdt(ll,ii,jj,kk)'
 assert test.count(line)==1
 test=test.replace(line,'''   idx=idx+1;expected(idx)=known(idx)/dt0
   if(jj>1.and..not.(ModelType==1.and.npx==0.and.ii==1).and. &
      .not.(Select_Scheme==1.and.npx==npx0-1.and.ii==nx_local)) &
      expected(idx)=expected(idx)-rdt(ll,ii,jj,kk)''')
 f.write_text(test,encoding='utf8')
 patch=''.join(difflib.unified_diff(old.splitlines(True),text.splitlines(True),fromfile='parent/src/Module_Krylov.f90',tofile='child/src/Module_Krylov.f90'))
 (C/'implicit_independent_rows.patch').write_text(patch,encoding='utf8')
 before={p.relative_to(P).as_posix():sha(p) for p in (P/'src').glob('*') if p.is_file() and not p.name.endswith('~')}
 after={p.relative_to(C).as_posix():sha(p) for p in (C/'src').glob('*') if p.is_file()}
 changed=[p for p in before if before[p]!=after[p]];assert changed==['src/Module_Krylov.f90'],changed
 report=dict(baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',parent=P.relative_to(R).as_posix(),child=C.relative_to(R).as_posix(),parent_source_sha256=before,child_source_sha256=after,changed_production_files=changed,raw_nonlinear_and_AD_changed=False,physical_BC_changed=False,selection='j=2..Ny-1; model1 omits the prescribed first-x row; first-order scheme omits the copied last-x row; shock H/V retained',raw_probe_metrics_changed=False,validation_status='pending',production_activated=False)
 (C/'IMPLICIT_ROW_MANIFEST.json').write_text(json.dumps(report,indent=2),encoding='utf8')
 print(json.dumps({k:v for k,v in report.items() if 'sha256' not in k},indent=2))
if __name__=='__main__':main()
