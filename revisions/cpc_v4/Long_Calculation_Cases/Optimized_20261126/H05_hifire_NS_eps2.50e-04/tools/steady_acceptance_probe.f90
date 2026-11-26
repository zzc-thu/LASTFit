! Read-only numerical probe: initializes or imports a native checkpoint, never advances time.
! Link against the frozen accepted production objects, excluding main.obj.
program steady_acceptance_probe
 use SF_CFD_Global
 use SF_Constant,only:FilesForContinue
 use MPI_Global
 use Krylov_SubSpace,only:validate_solver_options
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 real(8)::a(16),lo(16),hi(16),qscale(5),qmax(5),rs(5),rsmax(5)
 integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite,first_i,last_i,raw_unit,loc_unit,mloc(3),iloc(3)
 character(160)::native_file,location_file
 real(8)::independent(5),independent_max(5),proj_error(5),proj_max(5)
 real(8),allocatable::before_projection(:,:,:,:)
 call Parallel_Initilize
 call Read_Para
 call validate_solver_options
 call Parallel_SplitXZ
 call Initilize_SFSolver
 call Parallel_Allocate
 select case(ModelType)
 case(1)
   call Initial_Grid
 case(2)
   call Singular_Initial_Grid
 case(3)
   call Elliptical_Initial_Grid
 case(4)
   call Hifire5b_Initial_Grid
 end select
 call Calculate_Jaco
 if(ModelType==1)then
   call Initial_Fields
 else
   call Singular_Initial_Fields
 endif
 allocate(before_projection(5,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap))
 before_projection=Ucons0
 if(IF_Continue_Calculate==1)then
  write(native_file,'(a,a,i5.5,a)')'RESU/',trim(FilesForContinue),MyId,'.flowsfg'
  open(newunit=raw_unit,file=trim(native_file),form='unformatted',status='old')
  read(raw_unit)before_projection
  close(raw_unit)
 endif
 call Calculate_Flux
 call Calculate_TimeSteps(1)
 bad=0
 ! A legacy restart may contain NaNs in unused exterior ghosts. Judge the
 ! owned physical state/RHS; if a needed ghost is invalid, its stencil output
 ! will fail the owned-RHS check. Report exterior NaNs rather than hiding them.
 if(.not.all(ieee_is_finite(ucons0(:,1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(dUcons0(:,1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(jaco(1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(shockac(1:nx_local,1:nz_local))))bad=1
 unused_nonfinite=count(.not.ieee_is_finite(ucons0))- &
                  count(.not.ieee_is_finite(ucons0(:,1:nx_local,:,1:nz_local)))
 call MPI_Allreduce(unused_nonfinite,total_unused_nonfinite,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(bad,gbad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(gbad/=0)call MPI_Abort(MPI_COMM_WORLD,82,ierr)
 a=0.d0
 a(1)=minval(jaco(1:nx_local,:,1:nz_local))
 a(2)=minval(rho(1:nx_local,:,1:nz_local))
 a(3)=minval(p(1:nx_local,:,1:nz_local))
 a(4)=minval(shockh(1:nx_local,1:nz_local))
 a(5)=maxval(abs(shockv(1:nx_local,1:nz_local)))
 a(6)=maxval(abs(shockac(1:nx_local,1:nz_local)))
 a(7)=dt0
 do iv=1,5
   rs(iv)=maxval(abs(dUcons0(iv,1:nx_local,:,1:nz_local)))
   qscale(iv)=maxval(abs(ucons0(iv,1:nx_local,:,1:nz_local)))
 enddo
 call MPI_Allreduce(a,lo,16,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(a,hi,16,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(rs,rsmax,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(qscale,qmax,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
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

 write(location_file,'(a,i5.5,a)')'rhs_region_maxima_rank',MyId,'.csv'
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
 if(MyId==0)then
   open(newunit=iu,file='probe_metrics.csv',status='replace')
   write(iu,'(a)')'quantity,value'
   write(iu,'(a,es24.16)')'min_J,',lo(1)
   write(iu,'(a,es24.16)')'min_rho,',lo(2)
   write(iu,'(a,es24.16)')'min_p,',lo(3)
   write(iu,'(a,es24.16)')'min_H,',lo(4)
   write(iu,'(a,es24.16)')'shock_velocity_max,',hi(5)
   write(iu,'(a,es24.16)')'shock_acceleration_max,',hi(6)
   write(iu,'(a,es24.16)')'cfl_start_dt_bound,',lo(7)
   write(iu,'(a,i0)')'unused_exterior_Q_nonfinite,',total_unused_nonfinite
   do iv=1,5
     write(iu,'(a,i1,a,es24.16)')'rhs_',iv,',',rsmax(iv)
     write(iu,'(a,i1,a,es24.16)')'state_scale_',iv,',',max(1.d0,qmax(iv))
     write(iu,'(a,i1,a,es24.16)')'scaled_rhs_',iv,',',rsmax(iv)/max(1.d0,qmax(iv))
     write(iu,'(a,i1,a,es24.16)')'independent_rhs_',iv,',',independent_max(iv)
     write(iu,'(a,i1,a,es24.16)')'independent_scaled_rhs_',iv,',',independent_max(iv)/max(1.d0,qmax(iv))
     write(iu,'(a,i1,a,es24.16)')'projection_scaled_change_',iv,',',proj_max(iv)/max(1.d0,qmax(iv))

   enddo
   close(iu)
   write(*,*)'PRODUCTION_PROBE_COMPLETED: zero time steps; convergence not implied'
 endif
 call MPI_Finalize(ierr)
end program steady_acceptance_probe
