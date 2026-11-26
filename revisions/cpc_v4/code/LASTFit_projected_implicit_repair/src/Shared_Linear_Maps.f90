! Exact linear maps used by both the primal and its generated tangent.

subroutine sf_halo_scalar(f,nx,ny,nz,overlap,parity)
 use SF_CFD_Global,only: modeltype,nglobal=>Nz
 use MPI_Global,only:Parallel_Exchange
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),allocatable::total(:,:,:)
 if(modeltype /= 1 .and. parity /= 0) then
   allocate(total(1-overlap:nx+overlap,ny,1-overlap:nglobal+overlap))
   total=0.d0
   if(parity == 1) then
     call Parallel_Exchange_singularity(f,total)
   else
     call Parallel_Exchange_singularity_negative(f,total)
   endif
   deallocate(total)
 endif
 call Parallel_Exchange(f)
end subroutine sf_halo_scalar

subroutine sf_halo_scalar_d(f,fd,nx,ny,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_halo_scalar(f,nx,ny,nz,overlap,parity)
 call sf_halo_scalar(fd,nx,ny,nz,overlap,parity)
end subroutine sf_halo_scalar_d

subroutine sf_halo_vector(f,nx,ny,nz,overlap,parity)
 use SF_CFD_Global,only: modeltype,nglobal=>Nz
 use MPI_Global,only:Parallel_Exchange_NumVar
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),allocatable::total(:,:,:,:)
 if(modeltype /= 1 .and. parity /= 0) then
   allocate(total(5,1-overlap:nx+overlap,ny,1-overlap:nglobal+overlap))
   total=0.d0
   if(parity == 1) then
     call Parallel_Exchange_singularity_numvar(f,total)
   else
     call Parallel_Exchange_singularity_numvar_negative_1(f,total)
   endif
   deallocate(total)
 endif
 call Parallel_Exchange_NumVar(f)
end subroutine sf_halo_vector

subroutine sf_halo_vector_d(f,fd,nx,ny,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_halo_vector(f,nx,ny,nz,overlap,parity)
 call sf_halo_vector(fd,nx,ny,nz,overlap,parity)
end subroutine sf_halo_vector_d

subroutine sf_halo_surface(f,nx,nz,overlap,parity)
 use SF_CFD_Global,only: modeltype,nglobal=>Nz
 use MPI_Global,only:Parallel_Exchange_Surface
 implicit none
 integer,intent(in)::nx,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),allocatable::total(:,:)
 if(modeltype /= 1 .and. parity /= 0) then
   allocate(total(1-overlap:nx+overlap,1-overlap:nglobal+overlap))
   total=0.d0
   if(parity == 1) then
     call Parallel_Exchange_singularity_surface(f,total)
   else
     call Parallel_Exchange_singularity_surface_negative(f,total)
   endif
   deallocate(total)
 endif
 call Parallel_Exchange_Surface(f)
end subroutine sf_halo_surface

subroutine sf_halo_surface_d(f,fd,nx,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_halo_surface(f,nx,nz,overlap,parity)
 call sf_halo_surface(fd,nx,nz,overlap,parity)
end subroutine sf_halo_surface_d

subroutine sf_surf_x(df,f,nx,nz,overlap)
 use FD5_Order,only: Cal_Deri_SurfDxi_5th_ce
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call Cal_Deri_SurfDxi_5th_ce(df,f)
end subroutine sf_surf_x

subroutine sf_surf_x_d(df,dfd,f,fd,nx,nz,overlap)
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_surf_x(df,f,nx,nz,overlap)
 call sf_surf_x(dfd,fd,nx,nz,overlap)
end subroutine sf_surf_x_d

subroutine sf_surf_z(df,f,nx,nz,overlap)
 use FD5_Order,only: Cal_Deri_SurfDzeta_5th_ce
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call Cal_Deri_SurfDzeta_5th_ce(df,f)
end subroutine sf_surf_z

subroutine sf_surf_z_d(df,dfd,f,fd,nx,nz,overlap)
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_surf_z(df,f,nx,nz,overlap)
 call sf_surf_z(dfd,fd,nx,nz,overlap)
end subroutine sf_surf_z_d

subroutine sf_grad_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_ce
 use FD1st_order,only: Cal_Deri_Dxi_2nd_ce
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_2nd_ce(df,f)
 else
 call Cal_Deri_Dxi_5th_ce(df,f)
 endif
end subroutine sf_grad_x

subroutine sf_grad_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_x(df,f,nx,ny,nz,overlap)
 call sf_grad_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_x_d

subroutine sf_grad_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_ce
 use FD1st_order,only: Cal_Deri_Deta_2nd_ce
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_2nd_ce(df,f)
 else
 call Cal_Deri_Deta_5th_ce(df,f)
 endif
end subroutine sf_grad_y

subroutine sf_grad_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_y(df,f,nx,ny,nz,overlap)
 call sf_grad_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_y_d

subroutine sf_grad_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_ce_per
 use FD1st_order,only: Cal_Deri_Dzeta_2nd_ce_per
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_2nd_ce_per(df,f)
 else
 call Cal_Deri_Dzeta_5th_ce_per(df,f)
 endif
end subroutine sf_grad_z

subroutine sf_grad_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_z(df,f,nx,ny,nz,overlap)
 call sf_grad_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_z_d

subroutine sf_up_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_up_numvar
 use FD1st_order,only: Cal_Deri_Dxi_1st_up_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_1st_up_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_up_numvar(df,f)
 endif
end subroutine sf_up_x

subroutine sf_up_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_x(df,f,nx,ny,nz,overlap)
 call sf_up_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_x_d

subroutine sf_down_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_do_numvar
 use FD1st_order,only: Cal_Deri_Dxi_1st_do_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_1st_do_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_do_numvar(df,f)
 endif
end subroutine sf_down_x

subroutine sf_down_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_x(df,f,nx,ny,nz,overlap)
 call sf_down_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_x_d

subroutine sf_up_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_up_numvar
 use FD1st_order,only: Cal_Deri_Deta_1st_up_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_1st_up_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_up_numvar(df,f)
 endif
end subroutine sf_up_y

subroutine sf_up_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_y(df,f,nx,ny,nz,overlap)
 call sf_up_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_y_d

subroutine sf_down_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_do_numvar
 use FD1st_order,only: Cal_Deri_Deta_1st_do_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_1st_do_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_do_numvar(df,f)
 endif
end subroutine sf_down_y

subroutine sf_down_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_y(df,f,nx,ny,nz,overlap)
 call sf_down_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_y_d

subroutine sf_up_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_up_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_1st_up_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_1st_up_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_up_per_numvar(df,f)
 endif
end subroutine sf_up_z

subroutine sf_up_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_z(df,f,nx,ny,nz,overlap)
 call sf_up_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_z_d

subroutine sf_down_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_do_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_1st_do_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_1st_do_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_do_per_numvar(df,f)
 endif
end subroutine sf_down_z

subroutine sf_down_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_z(df,f,nx,ny,nz,overlap)
 call sf_down_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_z_d

subroutine sf_center_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_ce_numvar
 use FD1st_order,only: Cal_Deri_Dxi_2nd_ce_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_2nd_ce_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_ce_numvar(df,f)
 endif
end subroutine sf_center_x

subroutine sf_center_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_x(df,f,nx,ny,nz,overlap)
 call sf_center_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_x_d

subroutine sf_center_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_ce_numvar
 use FD1st_order,only: Cal_Deri_Deta_2nd_ce_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_2nd_ce_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_ce_numvar(df,f)
 endif
end subroutine sf_center_y

subroutine sf_center_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_y(df,f,nx,ny,nz,overlap)
 call sf_center_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_y_d

subroutine sf_center_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_ce_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_2nd_ce_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_2nd_ce_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_ce_per_numvar(df,f)
 endif
end subroutine sf_center_z

subroutine sf_center_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_z(df,f,nx,ny,nz,overlap)
 call sf_center_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_z_d
