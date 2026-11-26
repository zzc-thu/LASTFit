! Frozen-checkpoint diagnostic: one linear solve, no state update and no export.
program steady_linear_acceptance_audit
 use SF_CFD_Global
 use MPI_Global
 use Krylov_SubSpace,only:FormRHS,LinearOperatorAX,gmres,norm_vec,validate_solver_options,GMRES_Dimension,GMRES_Restarts
 use SF_Constant,only:MaxKrylovSubSpace,InnerGmresTol,MaxRestartedNumber
 implicit none
 real(8),allocatable::b(:),sol(:),action(:),err(:),selected_b(:),selected_err(:)
 real(8)::full_rhs,physical_rhs,full_error,physical_error
 integer::status,i,j,k,l,idx,iu
 logical::keep
 call Parallel_Initilize
 call Read_Para
 ! The job runner selects RK4 for general probes; this diagnostic audits GMRES.
 Select_Kind_Solver=3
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
 UconsOld=Ucons0;ShockH_old=ShockH;ShockV_old=ShockV
 allocate(b(Nsize),sol(Nsize),action(Nsize),err(Nsize),selected_b(Nsize),selected_err(Nsize))
 call FormRHS(Nsize,b)
 call gmres(Nsize,b,sol,GMRES_Dimension,InnerGmresTol,GMRES_Restarts,1,status=status)
 call LinearOperatorAX(Nsize,sol,action)
 err=b-action;selected_b=b;selected_err=err;idx=0
 do k=1,nz_local
 do j=1,Ny-1
 do i=1,nx_local
  keep=j>1
  if(ModelType==1.and.npx==0.and.i==1)keep=.false.
  if(Select_Scheme==1.and.npx==npx0-1.and.i==nx_local)keep=.false.
  do l=1,5
   idx=idx+1
   if(.not.keep)then
    selected_b(idx)=0.d0;selected_err(idx)=0.d0
   endif
  enddo
 enddo
 enddo
 enddo
 full_rhs=norm_vec(b);physical_rhs=norm_vec(selected_b)
 full_error=norm_vec(err);physical_error=norm_vec(selected_err)
 if(MyId==0)then
  open(newunit=iu,file='linear_acceptance_audit.csv',status='new')
  write(iu,'(a)')'quantity,value'
  write(iu,'(a,i0)')'linear_status,',status
  write(iu,'(a,i0)')'krylov_dimension,',GMRES_Dimension
  write(iu,'(a,i0)')'restart_budget,',GMRES_Restarts
  write(iu,'(a,es24.16)')'configured_relative_tolerance,',InnerGmresTol
  write(iu,'(a,es24.16)')'packed_rhs_L2,',full_rhs
  write(iu,'(a,es24.16)')'independent_rhs_L2,',physical_rhs
  write(iu,'(a,es24.16)')'packed_true_relative_residual,',full_error/max(full_rhs,tiny(1.d0))
  write(iu,'(a,es24.16)')'independent_true_relative_residual,',physical_error/max(physical_rhs,tiny(1.d0))
  write(iu,'(a,es24.16)')'independent_absolute_linear_residual,',physical_error
  write(iu,'(a,es24.16)')'algebraic_rhs_L2,',sqrt(max(0.d0,full_rhs**2-physical_rhs**2))
  close(iu)
  write(*,*)'LINEAR_ACCEPTANCE_AUDIT: no state update, no time steps, no convergence acceptance.'
 endif
 call MPI_Finalize(ierr)
end program steady_linear_acceptance_audit
