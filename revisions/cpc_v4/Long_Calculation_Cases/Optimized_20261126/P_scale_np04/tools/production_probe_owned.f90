! Read-only numerical probe: initializes or imports a native checkpoint, never advances time.
! Link against the frozen accepted production objects, excluding main.obj.
program production_probe
 use SF_CFD_Global
 use MPI_Global
 use Krylov_SubSpace,only:validate_solver_options
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 real(8)::a(16),lo(16),hi(16),qscale(5),qmax(5),rs(5),rsmax(5)
 integer::iv,iu,bad,gbad,unused_nonfinite,total_unused_nonfinite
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
   enddo
   close(iu)
   write(*,*)'PRODUCTION_PROBE_COMPLETED: zero time steps; convergence not implied'
 endif
 call MPI_Finalize(ierr)
end program production_probe
