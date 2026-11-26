"""Diagnostic-only independent-DOF/constraint residuals; preserve old raw norms."""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_portability_repair'
source=(P/'tests/production_probe_owned.f90').read_text(encoding='utf8')
source=source.replace('program production_probe','program steady_acceptance_probe')
source=source.replace(' use MPI_Global',' use SF_Constant,only:FilesForContinue\n use MPI_Global',1)
source=source.replace('integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite','integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite,first_i,last_i\n real(8)::independent(5),independent_max(5),proj_error(5),proj_max(5)\n real(8),allocatable::before_projection(:,:,:,:)')
source=source.replace(' call Calculate_Flux\n',' allocate(before_projection(5,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap))\n before_projection=Ucons0\n call Calculate_Flux\n',1)
source=source.replace('integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite,first_i,last_i','integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite,first_i,last_i,raw_unit,loc_unit,mloc(3),iloc(3)\n character(160)::native_file,location_file')
source=source.replace(' before_projection=Ucons0\n',''' before_projection=Ucons0
 if(IF_Continue_Calculate==1)then
  write(native_file,'(a,a,i5.5,a)')'RESU/',trim(FilesForContinue),MyId,'.flowsfg'
  open(newunit=raw_unit,file=trim(native_file),form='unformatted',status='old')
  read(raw_unit)before_projection
  close(raw_unit)
 endif
''')
target=" call MPI_Allreduce(qscale,qmax,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)"
assert target in source
insert='''
 ! Only independent flow equations belong in the differential convergence norm.
 ! Wall and fitted-shock states, and prescribed streamwise extrapolation rows,
 ! are algebraic. Keep their raw PDE residual in the original output below.
 first_i=1;last_i=nx_local
 if(ModelType==1.and.npx==0)first_i=2
 if(Select_Scheme==1.and.npx==npx0-1)last_i=nx_local-1
 do iv=1,5
  independent(iv)=maxval(abs(dUcons0(iv,first_i:last_i,2:Ny-1,1:nz_local)))
  proj_error(iv)=maxval(abs(Ucons0(iv,1:nx_local,:,1:nz_local)- &
                        before_projection(iv,1:nx_local,:,1:nz_local)))
 enddo
 call MPI_Allreduce(independent,independent_max,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(proj_error,proj_max,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
'''
source=source.replace(target,target+insert)
source=source.replace(' if(MyId==0)then', ''' write(location_file,'(a,i5.5,a)')'rhs_region_maxima_rank',MyId,'.csv'
 open(newunit=loc_unit,file=trim(location_file),status='new')
 write(loc_unit,'(a)')'component,raw_max,i,j,k,independent_max,independent_i,independent_j,independent_k'
 do iv=1,5
  mloc=maxloc(abs(dUcons0(iv,1:nx_local,:,1:nz_local)))
  iloc=maxloc(abs(dUcons0(iv,first_i:last_i,2:Ny-1,1:nz_local)))
  write(loc_unit,'(i0,",",es24.16,3(",",i0),",",es24.16,3(",",i0))') &
     iv,rs(iv),I_offset(npx)+mloc(1)-1,mloc(2),K_offset(npz)+mloc(3)-1, &
     independent(iv),I_offset(npx)+iloc(1)+first_i-2,iloc(2)+1,K_offset(npz)+iloc(3)-1
 enddo
 close(loc_unit)
 if(MyId==0)then''',1)
line="     write(iu,'(a,i1,a,es24.16)')'scaled_rhs_',iv,',',rsmax(iv)/max(1.d0,qmax(iv))"
assert line in source
source=source.replace(line,line+'''
     write(iu,'(a,i1,a,es24.16)')'independent_rhs_',iv,',',independent_max(iv)
     write(iu,'(a,i1,a,es24.16)')'independent_scaled_rhs_',iv,',',independent_max(iv)/max(1.d0,qmax(iv))
     write(iu,'(a,i1,a,es24.16)')'projection_scaled_change_',iv,',',proj_max(iv)/max(1.d0,qmax(iv))
''')
out=P/'tests/steady_acceptance_probe.f90';out.write_text(source,encoding='utf8')
(R/'revision/steady_acceptance_probe_scope.json').write_text(json.dumps(dict(driver_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),production_math_modified=False,raw_all_owned_rhs_preserved=True,independent_equations='j=2..Ny-1; omit prescribed model1 first-x row and first-order copied outlet row',constraint_test='same-state projection change; shock V and acceleration separately',scope='Diagnostic correction, not a relaxed threshold or changed discrete solver'),indent=2),encoding='utf8')
print('Prepared separate independent-equation acceptance probe; old raw diagnostics preserved.')
