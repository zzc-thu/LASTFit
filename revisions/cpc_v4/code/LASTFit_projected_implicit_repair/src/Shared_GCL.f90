! Conservative space/time metric primal; Cartesian component x is the volume potential.
! All discrete curls use the SAME tensor-product derivative as the flux centre.
subroutine sf_gcl_geometry(x,y,z,wx,wy,wz,nx,ny,nz,overlap,a,at,volume,volumet,b,dr)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::x(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),y(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & z(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wx(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & wy(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wz(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::a(3,3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),at(3,3,1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap),volume(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),volumet(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap),b(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dr(3,3,1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap)
 real(8)::dx(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dy(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dz(3, &
      & 1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dwy(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dwz(3, &
      & 1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::pot(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),tpot(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),p(3, &
      & 1-overlap:nx+overlap,ny,1-overlap:nz+overlap),ct(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & da(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dt(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & s(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 integer::d,p0
 ! Raw coordinates include a possible affine-periodic z component (regular model).
 do d=1,3
   call sf_metric_grad(dx(d,:,:,:),x,d,1,1,nx,ny,nz,overlap)
   call sf_metric_grad(dy(d,:,:,:),y,d,1,1,nx,ny,nz,overlap)
   call sf_metric_grad(dz(d,:,:,:),z,d,1,1,nx,ny,nz,overlap)
   call sf_metric_grad(dwy(d,:,:,:),wy,d,1,0,nx,ny,nz,overlap)
   call sf_metric_grad(dwz(d,:,:,:),wz,d,1,0,nx,ny,nz,overlap)
 enddo
 do d=1,3
   dr(1,d,:,:,:)=dx(d,:,:,:);dr(2,d,:,:,:)=dy(d,:,:,:);dr(3,d,:,:,:)=dz(d,:,:,:)
 enddo
 ! A_x=curl(y grad z), A_y=-curl(x grad z), A_z=curl(x grad y).
 ! Avoid multiplying by unwrapped z itself, so regular periodic extrusion is valid.
 do d=1,3
   pot(d,:,:,:)=y*dz(d,:,:,:)
   tpot(d,:,:,:)=wy*dz(d,:,:,:)+y*dwz(d,:,:,:)
 enddo
 call sf_metric_curl(pot,nx,ny,nz,overlap,a(:,1,:,:,:))
 call sf_metric_curl(tpot,nx,ny,nz,overlap,at(:,1,:,:,:))
 do d=1,3
   pot(d,:,:,:)=-x*dz(d,:,:,:)
   tpot(d,:,:,:)=-wx*dz(d,:,:,:)-x*dwz(d,:,:,:)
 enddo
 call sf_metric_curl(pot,nx,ny,nz,overlap,a(:,2,:,:,:))
 call sf_metric_curl(tpot,nx,ny,nz,overlap,at(:,2,:,:,:))
 do d=1,3
   pot(d,:,:,:)=x*dy(d,:,:,:)
   tpot(d,:,:,:)=wx*dy(d,:,:,:)+x*dwy(d,:,:,:)
 enddo
 call sf_metric_curl(pot,nx,ny,nz,overlap,a(:,3,:,:,:))
 call sf_metric_curl(tpot,nx,ny,nz,overlap,at(:,3,:,:,:))
 ! V=div(x A_x). Differentiate this exact DISCRETE definition in time.
 volume=0.d0;volumet=0.d0
 do d=1,3
   p0=-1
   if(d==1)p0=1
   s=x*a(d,1,:,:,:)
   call sf_metric_grad(da,s,d,p0,0,nx,ny,nz,overlap)
   s=wx*a(d,1,:,:,:)+x*at(d,1,:,:,:)
   call sf_metric_grad(dt,s,d,p0,0,nx,ny,nz,overlap)
   volume=volume+da;volumet=volumet+dt
 enddo
 ! T_t=wy grad z+y grad wz-grad(y wz); curl(T_t)=d A_x/dt exactly.
 ! The subtracted discrete gradient restores the correct continuum grid flux.
 s=y*wz
 do d=1,3
   call sf_metric_grad(da,s,d,1,0,nx,ny,nz,overlap)
   p(d,:,:,:)=wy*dz(d,:,:,:)+y*dwz(d,:,:,:)-da
   pot(d,:,:,:)=x*p(d,:,:,:)
 enddo
 call sf_metric_curl(pot,nx,ny,nz,overlap,ct)
 do d=1,3
   b(d,:,:,:)=-wx*a(d,1,:,:,:)-x*at(d,1,:,:,:)+ct(d,:,:,:)
 enddo
end subroutine sf_gcl_geometry

subroutine sf_metric_curl(p,nx,ny,nz,overlap,c)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::p(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::c(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::a(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_metric_grad(a,p(3,:,:,:),2,1,0,nx,ny,nz,overlap)
 call sf_metric_grad(b,p(2,:,:,:),3,1,0,nx,ny,nz,overlap)
 c(1,:,:,:)=a-b
 call sf_metric_grad(a,p(1,:,:,:),3,-1,0,nx,ny,nz,overlap)
 call sf_metric_grad(b,p(3,:,:,:),1,1,0,nx,ny,nz,overlap)
 c(2,:,:,:)=a-b
 call sf_metric_grad(a,p(2,:,:,:),1,1,0,nx,ny,nz,overlap)
 call sf_metric_grad(b,p(1,:,:,:),2,-1,0,nx,ny,nz,overlap)
 c(3,:,:,:)=a-b
end subroutine sf_metric_curl
