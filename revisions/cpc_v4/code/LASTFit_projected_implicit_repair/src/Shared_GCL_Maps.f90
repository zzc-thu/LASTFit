! MPI/FD callbacks with exact tangent actions; no differentiated solver state.
subroutine sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
 use SF_CFD_Global,only:modeltype
 use MPI_Global,only:npx,npx0
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::tmp(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 integer::pout,g
 tmp=f
 if(raw==0)call sf_halo_scalar(tmp,nx,ny,nz,overlap,parity)
 select case(dir)
 case(1);call sf_grad_x(df,tmp,nx,ny,nz,overlap)
 case(2);call sf_grad_y(df,tmp,nx,ny,nz,overlap)
 case(3);call sf_grad_z(df,tmp,nx,ny,nz,overlap)
 end select
 pout=parity
 if(dir==1)pout=-parity
 call sf_halo_scalar(df,nx,ny,nz,overlap,pout)
 ! Physical radial end ghosts are not used by the one-sided closures, but
 ! must remain finite when geometric products/primitive fluxes are formed.
 ! This linear extension does not change ANY physical metric row.
 if(npx==0 .and. modeltype==1)then
   do g=1,overlap
     df(1-g,:,:)=df(1,:,:)
   enddo
 endif
 if(npx==npx0-1)then
   do g=1,overlap
     df(nx+g,:,:)=df(nx,:,:)
   enddo
 endif
end subroutine

subroutine sf_metric_grad_d(df,dfd,f,fd,dir,parity,raw,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
 call sf_metric_grad(dfd,fd,dir,parity,raw,nx,ny,nz,overlap)
end subroutine

subroutine sf_lf_bound(alpha,sigma,nx,ny,nz,overlap)
 use SF_CFD_Global,only:global_nx=>nx,global_ny=>ny,global_nz=>nz
 use MPI_Global,only:MPI_DOUBLE_PRECISION,MPI_MAX,MPI_SUM,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::alpha
 integer::power
 real(8)::localmax,scale,localsum,totalsum
 power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))
 ! Smooth mesh-dependent lp bound >= every point speed, constant in the differenced direction.
 ! power >= 2 log2(N) bounds the norm inflation by sqrt(2), uniformly in mesh size.
 ! max is ONLY a scaling device; the lp result is smooth and its derivative below
 ! includes all ranks. No numerical flux coefficient is frozen in differentiation.
 localmax=maxval(abs(sigma(1:nx,:,1:nz)))
 call MPI_Allreduce(localmax,scale,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(scale==0.d0)then
   alpha=0.d0
 else
   localsum=sum((sigma(1:nx,:,1:nz)/scale)**power)
   call MPI_Allreduce(localsum,totalsum,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
   alpha=scale*totalsum**(1.d0/power)
 endif
end subroutine

subroutine sf_lf_bound_d(alpha,alphad,sigma,sigmad,nx,ny,nz,overlap)
 use SF_CFD_Global,only:global_nx=>nx,global_ny=>ny,global_nz=>nz
 use MPI_Global,only:MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),sigmad(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::alpha,alphad
 integer::power
 real(8)::localsum
 power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))
 call sf_lf_bound(alpha,sigma,nx,ny,nz,overlap)
 alphad=0.d0
 if(alpha>0.d0)then
   localsum=sum((sigma(1:nx,:,1:nz)/alpha)**(power-1)*sigmad(1:nx,:,1:nz))
   call MPI_Allreduce(localsum,alphad,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 endif
end subroutine

subroutine sf_global_lf_rates(alpha)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global,only:nx_local,ny,nz_local,cs,bigu_xi,bigu_eta,bigu_zeta,nablaxi,nablaeta,nablazeta,jaco
 implicit none
 real(8),intent(out)::alpha(3)
 real(8)::speed(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 speed=(sqrt(bigu_xi**2+(LaxFriSmall*cs*nablaxi)**2)+cs*nablaxi)/jaco
 call sf_lf_bound(alpha(1),speed,nx_local,ny,nz_local,overlap)
 speed=(sqrt(bigu_eta**2+(LaxFriSmall*cs*nablaeta)**2)+cs*nablaeta)/jaco
 call sf_lf_bound(alpha(2),speed,nx_local,ny,nz_local,overlap)
 speed=(sqrt(bigu_zeta**2+(LaxFriSmall*cs*nablazeta)**2)+cs*nablazeta)/jaco
 call sf_lf_bound(alpha(3),speed,nx_local,ny,nz_local,overlap)
end subroutine
