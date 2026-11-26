! Geometry-only native template writer: no residual evaluation or time step.
! The constant Q is a placeholder, never a converged initial flow.
program native_grid_template
 use SF_CFD_Global
 use MPI_Global
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 integer::native_unit,bad,gbad
 character(200)::name
 call Parallel_Initilize
 call Read_Para
 if((ModelType/=4.and.ModelType/=1).or.IF_Continue_Calculate/=0)call MPI_Abort(MPI_COMM_WORLD,91,ierr)
 call Parallel_SplitXZ
 call Initilize_SFSolver
 call Parallel_Allocate
 if(ModelType==4)then
  call Hifire5b_Initial_Grid
 else
  call Initial_Grid
 endif
 bad=0
 if(.not.all(ieee_is_finite(X_grid(1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(Y_grid(1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(Z_grid(1:nx_local,:,1:nz_local))))bad=1
 if(minval(ShockH(1:nx_local,1:nz_local))<=0.d0)bad=1
 call MPI_Allreduce(bad,gbad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(gbad/=0)call MPI_Abort(MPI_COMM_WORLD,92,ierr)
 Ucons0=0.d0
 Ucons0(1,:,:,:)=1.d0
 Ucons0(2,:,:,:)=U_inf
 Ucons0(3,:,:,:)=V_inf
 Ucons0(4,:,:,:)=W_inf
 Ucons0(5,:,:,:)=P_inf/(Gamma-1.d0)+.5d0*(U_inf**2+V_inf**2+W_inf**2)
 write(name,'(a,i5.5,a)')'GridTemplate/SF_Results',MyId,'.flowsfg'
 open(newunit=native_unit,file=trim(name),form='unformatted',status='new')
 write(native_unit)Ucons0
 write(native_unit)X_grid
 write(native_unit)Y_grid
 write(native_unit)Z_grid
 close(native_unit)
 write(name,'(a,i5.5,a)')'GridTemplate/SF_Results',MyId,'.shksfg'
 open(newunit=native_unit,file=trim(name),form='unformatted',status='new')
 write(native_unit)ShockH
 write(native_unit)ShockV
 close(native_unit)
 call MPI_Barrier(MPI_COMM_WORLD,ierr)
 if(MyId==0)write(*,*)'GRID_TEMPLATE_WRITTEN: zero RHS evaluations; zero time steps; Q is placeholder'
 call Parallel_Finalize
end program native_grid_template
