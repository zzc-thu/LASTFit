program native_case_preflight
 use SF_CFD_Global
 use MPI_Global
 use Krylov_SubSpace,only:validate_solver_options
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 real(8)::local(8),global_min(8),global_max(8),d0,head0(50),head1(51),head2(101),head_error
 real(8),allocatable::data0(:,:,:,:),data1(:,:,:,:),surface0(:,:,:),surface1(:,:,:)
 integer::i,j,k,unit0,bad,global_bad,ix,kz
 call sf_symmetric_head(head0,50,.2d0,1.d0)
 call sf_symmetric_head(head1,51,.2d0,1.d0)
 call sf_symmetric_head(head2,101,.2d0,1.d0)
 head_error=max(maxval(abs(head0+head0(50:1:-1))),maxval(abs(head1+head1(51:1:-1))), &
                maxval(abs(head1-head2(1:101:2))))
 if(head_error>1.d-14.or.any(head0(2:50)<=head0(1:49)).or.any(head1(2:51)<=head1(1:50))) &
   error stop 'Invalid symmetric/nested head distribution'
 if(abs(head0(1)+1.d0)>1.d-14.or.abs(head0(50)-1.d0)>1.d-14.or.abs(head1(26))>1.d-14) &
   error stop 'Invalid head endpoints or midpoint'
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
 bad=0
 if(.not.all(ieee_is_finite(jaco(1:nx_local,:,1:nz_local))))bad=1
 if(minval(jaco(1:nx_local,:,1:nz_local))<=0.d0)bad=1
 call MPI_Allreduce(bad,global_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(global_bad/=0)then
   if(MyId==0)write(*,*)'PREFLIGHT_FAILED: non-positive/nonfinite initial physical Jacobian'
   call MPI_Abort(MPI_COMM_WORLD,81,ierr)
 endif
 if(ModelType==1)then
   call Initial_Fields
 else
   call Singular_Initial_Fields
 endif
 call Calculate_Flux
 bad=0
 if(.not.all(ieee_is_finite(ucons0)).or..not.all(ieee_is_finite(dUcons0)))bad=1
 if(.not.all(ieee_is_finite(shockac)))bad=1
 if(minval(rho(1:nx_local,:,1:nz_local))<=0.d0.or.minval(p(1:nx_local,:,1:nz_local))<=0.d0)bad=1
 call MPI_Allreduce(bad,global_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(global_bad/=0)then
   if(MyId==0)write(*,*)'PREFLIGHT_FAILED: inadmissible initial projected state or residual'
   call MPI_Abort(MPI_COMM_WORLD,82,ierr)
 endif
 local(1)=minval(jaco(1:nx_local,:,1:nz_local))
 local(2)=minval(rho(1:nx_local,:,1:nz_local))
 local(3)=minval(p(1:nx_local,:,1:nz_local))
 local(4)=minval(shockh(1:nx_local,1:nz_local))
 local(5)=huge(1.d0)
 do k=1,nz_local
 do i=1,nx_local
   d0=sqrt((x_grid(i,2,k)-x_grid(i,1,k))**2+(y_grid(i,2,k)-y_grid(i,1,k))**2 &
      +(z_grid(i,2,k)-z_grid(i,1,k))**2)
   local(5)=min(local(5),d0)
 enddo
 enddo
 local(6)=maxval(abs(dUcons0(:,1:nx_local,:,1:nz_local)))
 local(7)=maxval(abs(shockac(1:nx_local,1:nz_local)))
 local(8)=real(Nsize,8)
 call MPI_Allreduce(local,global_min,8,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(local,global_max,8,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
   open(newunit=unit0,file='preflight.csv',status='replace')
   write(unit0,'(a)')'quantity,min_rank_value,max_rank_value'
   write(unit0,'(a,2(",",es24.16))')'head_distribution_error',head_error,head_error
   write(unit0,'(a,2(",",es24.16))')'positive_J',global_min(1),global_max(1)
   write(unit0,'(a,2(",",es24.16))')'positive_rho',global_min(2),global_max(2)
   write(unit0,'(a,2(",",es24.16))')'positive_p',global_min(3),global_max(3)
   write(unit0,'(a,2(",",es24.16))')'positive_H',global_min(4),global_max(4)
   write(unit0,'(a,2(",",es24.16))')'first_wall_spacing',global_min(5),global_max(5)
   write(unit0,'(a,2(",",es24.16))')'initial_rhs_max',global_min(6),global_max(6)
   write(unit0,'(a,2(",",es24.16))')'initial_shock_acceleration_max',global_min(7),global_max(7)
   close(unit0)
   write(*,*)'PREFLIGHT_PASS: zero time steps; not a converged flow solution'
 endif
 allocate(data0(14,nx,ny,nz),data1(14,nx,ny,nz),surface0(3,nx,nz),surface1(3,nx,nz))
 data0=0.d0;surface0=0.d0
 do k=1,nz_local
 kz=K_offset(npz)+k-1
 do i=1,nx_local
 ix=I_offset(npx)+i-1
   surface0(:,ix,kz)=[shockh(i,k),shockv(i,k),shockac(i,k)]
 do j=1,ny
   data0(1:3,ix,j,kz)=[x_grid(i,j,k),y_grid(i,j,k),z_grid(i,j,k)]
   data0(4:8,ix,j,kz)=ucons0(:,i,j,k)
   data0(9,ix,j,kz)=jaco(i,j,k)
   data0(10:14,ix,j,kz)=dUcons0(:,i,j,k)
 enddo
 enddo
 enddo
 call MPI_Reduce(data0,data1,size(data0),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 call MPI_Reduce(surface0,surface1,size(surface0),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
   open(newunit=unit0,file='preflight_fields.bin',form='unformatted',access='stream',status='replace')
   write(unit0)nx,ny,nz,data1,surface1
   close(unit0)
 endif
 call MPI_Finalize(ierr)
end program
