! Geometry-only native template writer: no residual evaluation or time step.
! The constant Q is a placeholder, never a converged initial flow.
program native_hifire_grid_light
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
 call allocate_grid_only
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
contains
subroutine allocate_grid_only
 integer::nx_min,nx_max,nz_min,nz_max,nz_total_max
 nx_min=1-overlap;nx_max=nx_local+overlap
 nz_min=1-overlap;nz_max=nz_local+overlap;nz_total_max=Nz+overlap
 allocate(Sxi_Surface(nx_min:nx_max,nz_min:nz_max))
 Sxi_Surface=0.d0
 allocate(Sxi_Surface_total(nx_min:nx_max,nz_min:nz_total_max))
 Sxi_Surface_total=0.d0
 allocate(WallSX(nx_min:nx_max,nz_min:nz_max))
 WallSX=0.d0
 allocate(WallSY(nx_min:nx_max,nz_min:nz_max))
 WallSY=0.d0
 allocate(WallSZ(nx_min:nx_max,nz_min:nz_max))
 WallSZ=0.d0
 allocate(WallSXdxi(nx_min:nx_max,nz_min:nz_max))
 WallSXdxi=0.d0
 allocate(WallSYdxi(nx_min:nx_max,nz_min:nz_max))
 WallSYdxi=0.d0
 allocate(WallSZdxi(nx_min:nx_max,nz_min:nz_max))
 WallSZdxi=0.d0
 allocate(WallSXdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSXdzeta=0.d0
 allocate(WallSYdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSYdzeta=0.d0
 allocate(WallSZdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSZdzeta=0.d0
 allocate(WALLSX_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSX_total=0.d0
 allocate(WALLSY_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSY_total=0.d0
 allocate(WALLSZ_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZ_total=0.d0
 allocate(WALLSXdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSXdxi_total=0.d0
 allocate(WALLSYdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSYdxi_total=0.d0
 allocate(WALLSZdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZdxi_total=0.d0
 allocate(WALLSXdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSXdzeta_total=0.d0
 allocate(WALLSYdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSYdzeta_total=0.d0
 allocate(WALLSZdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZdzeta_total=0.d0
 allocate(WallNormalX(nx_min:nx_max,nz_min:nz_max))
 WallNormalX=0.d0
 allocate(WallNormalY(nx_min:nx_max,nz_min:nz_max))
 WallNormalY=0.d0
 allocate(WallNormalZ(nx_min:nx_max,nz_min:nz_max))
 WallNormalZ=0.d0
 allocate(WallNormalXdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalXdxi=0.d0
 allocate(WallNormalYdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalYdxi=0.d0
 allocate(WallNormalZdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalZdxi=0.d0
 allocate(WallNormalXdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalXdzeta=0.d0
 allocate(WallNormalYdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalYdzeta=0.d0
 allocate(WallNormalZdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalZdzeta=0.d0
 allocate(WallNormalX_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalX_total=0.d0
 allocate(WallNormalY_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalY_total=0.d0
 allocate(WallNormalZ_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZ_total=0.d0
 allocate(WallNormalXdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalXdxi_total=0.d0
 allocate(WallNormalYdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalYdxi_total=0.d0
 allocate(WallNormalZdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZdxi_total=0.d0
 allocate(WallNormalXdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalXdzeta_total=0.d0
 allocate(WallNormalYdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalYdzeta_total=0.d0
 allocate(WallNormalZdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZdzeta_total=0.d0
 allocate(Heta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Heta=0.d0
 allocate(HetaDxi(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDxi=0.d0
 allocate(HetaDeta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDeta=0.d0
 allocate(HetaDzeta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDzeta=0.d0
 allocate(HetaDxi_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDxi_total=0.d0
 allocate(HetaDeta_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDeta_total=0.d0
 allocate(HetaDzeta_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDzeta_total=0.d0
 allocate(X_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 X_grid=0.d0
 allocate(Y_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Y_grid=0.d0
 allocate(Z_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Z_grid=0.d0
 allocate(X_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 X_grid_total=0.d0
 allocate(Y_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 Y_grid_total=0.d0
 allocate(Z_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 Z_grid_total=0.d0
 allocate(Ucons0(1:NumVar,nx_min:nx_max,1:Ny,nz_min:nz_max))
 Ucons0=0.d0
 allocate(ShockH(nx_min:nx_max,nz_min:nz_max))
 ShockH=0.d0
 allocate(ShockV(nx_min:nx_max,nz_min:nz_max))
 ShockV=0.d0
 allocate(ShockH_total(nx_min:nx_max,nz_min:nz_total_max))
 ShockH_total=0.d0
 allocate(ShockV_total(nx_min:nx_max,nz_min:nz_total_max))
 ShockV_total=0.d0
end subroutine allocate_grid_only
end program native_hifire_grid_light
