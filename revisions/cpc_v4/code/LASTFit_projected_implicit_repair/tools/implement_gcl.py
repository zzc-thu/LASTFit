"""Introduce one conservative geometry primal and differentiable LF bounds.

Run once on the verified C01 copy. Never run the C01 source preparer afterward.
"""
from pathlib import Path
root=Path(__file__).resolve().parents[1];src=root/'src'
shape='1-overlap:nx+overlap,ny,1-overlap:nz+overlap'
geometry='''! Conservative space/time metric primal; Cartesian component x is the volume potential.
! All discrete curls use the SAME tensor-product derivative as the flux centre.
subroutine sf_gcl_geometry(x,y,z,wx,wy,wz,nx,ny,nz,overlap,a,at,volume,volumet,b,dr)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::x(SHAPE),y(SHAPE),z(SHAPE),wx(SHAPE),wy(SHAPE),wz(SHAPE)
 real(8),intent(out)::a(3,3,SHAPE),at(3,3,SHAPE),volume(SHAPE),volumet(SHAPE),b(3,SHAPE),dr(3,3,SHAPE)
 real(8)::dx(3,SHAPE),dy(3,SHAPE),dz(3,SHAPE),dwy(3,SHAPE),dwz(3,SHAPE)
 real(8)::pot(3,SHAPE),tpot(3,SHAPE),p(3,SHAPE),ct(3,SHAPE),da(SHAPE),dt(SHAPE),s(SHAPE)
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
 real(8),intent(in)::p(3,SHAPE)
 real(8),intent(out)::c(3,SHAPE)
 real(8)::a(SHAPE),b(SHAPE)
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
'''.replace('SHAPE',shape)
(src/'Shared_GCL.f90').write_text(geometry,encoding='utf-8')
maps='''! MPI/FD callbacks with exact tangent actions; no differentiated solver state.
subroutine sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
 use SF_CFD_Global,only:modeltype
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(SHAPE)
 real(8),intent(out)::df(SHAPE)
 real(8)::tmp(SHAPE)
 integer::pout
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
end subroutine

subroutine sf_metric_grad_d(df,dfd,f,fd,dir,parity,raw,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(SHAPE),fd(SHAPE)
 real(8),intent(out)::df(SHAPE),dfd(SHAPE)
 call sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
 call sf_metric_grad(dfd,fd,dir,parity,raw,nx,ny,nz,overlap)
end subroutine

subroutine sf_lf_bound(alpha,sigma,nx,ny,nz,overlap)
 use MPI_Global,only:MPI_Allreduce,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_SUM,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(SHAPE)
 real(8),intent(out)::alpha
 real(8)::localmax,scale,localsum,totalsum
 ! Smooth l16 bound >= every point speed, constant in the differenced direction.
 ! max is ONLY a scaling device; the l16 result is smooth and its derivative below
 ! includes all ranks. No numerical flux coefficient is frozen in differentiation.
 localmax=maxval(abs(sigma(1:nx,:,1:nz)))
 call MPI_Allreduce(localmax,scale,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(scale==0.d0)then
   alpha=0.d0
 else
   localsum=sum((sigma(1:nx,:,1:nz)/scale)**16)
   call MPI_Allreduce(localsum,totalsum,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
   alpha=scale*totalsum**(1.d0/16.d0)
 endif
end subroutine

subroutine sf_lf_bound_d(alpha,alphad,sigma,sigmad,nx,ny,nz,overlap)
 use MPI_Global,only:MPI_Allreduce,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(SHAPE),sigmad(SHAPE)
 real(8),intent(out)::alpha,alphad
 real(8)::localsum
 call sf_lf_bound(alpha,sigma,nx,ny,nz,overlap)
 alphad=0.d0
 if(alpha>0.d0)then
   localsum=sum((sigma(1:nx,:,1:nz)/alpha)**15*sigmad(1:nx,:,1:nz))
   call MPI_Allreduce(localsum,alphad,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 endif
end subroutine
'''.replace('SHAPE',shape)
(src/'Shared_GCL_Maps.f90').write_text(maps,encoding='utf-8')

# This snippet is shared verbatim by the explicit primal and the global adapter.
s='1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap'
declarations=f'''    real(8)::gcl_a(3,3,{s}),gcl_at(3,3,{s}),gcl_b(3,{s})
    real(8)::gcl_vol({s}),gcl_vt({s}),gcl_dr(3,3,{s}),gcl_w(3,{s})
    real(8)::lf_sigma(3,{s}),lf_alpha(3),gcl_dot
'''
geo='''    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      x_grid(i,j,k)=wallsx(i,k)+wallnormalx(i,k)*shockh(i,k)*heta(i,j,k)
      y_grid(i,j,k)=wallsy(i,k)+wallnormaly(i,k)*shockh(i,k)*heta(i,j,k)
      z_grid(i,j,k)=wallsz(i,k)+wallnormalz(i,k)*shockh(i,k)*heta(i,j,k)
      gcl_w(1,i,j,k)=wallnormalx(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(2,i,j,k)=wallnormaly(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(3,i,j,k)=wallnormalz(i,k)*shockv(i,k)*heta(i,j,k)
    enddo
    enddo
    enddo
    call sf_gcl_geometry(x_grid,y_grid,z_grid,gcl_w(1,:,:,:),gcl_w(2,:,:,:),gcl_w(3,:,:,:), &
      nx_local,ny_local,nz_local,overlap,gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,gcl_dr)
    jaco=1.d0/gcl_vol
    invjacodt=gcl_vt
'''
for d,n in enumerate(['dxi','deta','dzeta'],1):
    for c,x in enumerate('xyz',1):geo+=f'    d{x}{n}=gcl_dr({c},{d},:,:,:)\n'
for d,n in enumerate(['dxi','deta','dzeta'],1):
    for c,x in enumerate('xyz',1):geo+=f'    {n}d{x}=jaco*gcl_a({d},{c},:,:,:)\n'
    geo+=f'    {n}dt=jaco*gcl_b({d},:,:,:)\n'
for n,ds in [('xi','dxi'),('eta','deta'),('zeta','dzeta')]:
    geo+=f'    nabla{n}=sqrt({ds}dx**2+{ds}dy**2+{ds}dz**2)\n'
geo+='''    call sf_surf_x(shockhdxi,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdxi,nx_local,nz_local,overlap,-1)
    call sf_surf_z(shockhdzeta,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdzeta,nx_local,nz_local,overlap,1)
    call sf_surf_x(shockvdxi,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdxi,nx_local,nz_local,overlap,-1)
    call sf_surf_z(shockvdzeta,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdzeta,nx_local,nz_local,overlap,1)
    j=ny_local
    do k=1-overlap,nz_local+overlap
    do i=1-overlap,nx_local+overlap
      shocknormalx(i,k)=detadx(i,j,k)/nablaeta(i,j,k)
      shocknormaly(i,k)=detady(i,j,k)/nablaeta(i,j,k)
      shocknormalz(i,k)=detadz(i,j,k)/nablaeta(i,j,k)
      shockxtau(i,k)=wallnormalx(i,k)*shockv(i,k)
      shockytau(i,k)=wallnormaly(i,k)*shockv(i,k)
      shockztau(i,k)=wallnormalz(i,k)*shockv(i,k)
      shockvn(i,k)=shocknormalx(i,k)*shockxtau(i,k)+shocknormaly(i,k)*shockytau(i,k)+shocknormalz(i,k)*shockztau(i,k)
      gcl_dot=shocknormalx(i,k)*gcl_at(2,1,i,j,k)+shocknormaly(i,k)*gcl_at(2,2,i,j,k)+shocknormalz(i,k)*gcl_at(2,3,i,j,k)
      ax_tau(i,k)=jaco(i,j,k)*(gcl_at(2,1,i,j,k)-shocknormalx(i,k)*gcl_dot)/nablaeta(i,j,k)
      ay_tau(i,k)=jaco(i,j,k)*(gcl_at(2,2,i,j,k)-shocknormaly(i,k)*gcl_dot)/nablaeta(i,j,k)
      az_tau(i,k)=jaco(i,j,k)*(gcl_at(2,3,i,j,k)-shocknormalz(i,k)*gcl_dot)/nablaeta(i,j,k)
    enddo
    enddo
'''
p=src/'Unified_Primal.f90';t=p.read_text(encoding='utf-8')
t=t.replace('    integer::i,j,k,l','    integer::i,j,k,l\n'+declarations,1)
start=t.index('    do k = 1-overlap,nz_local+overlap',t.index('allocate(fgcv_free_tau'))
end=t.index('    call sf_project_given_normal',start)
t=t[:start]+geo+t[end:]
marker='               do l=1,5\n                   invfhat'
t=t.replace(marker,'               lf_sigma(1,i,j,k)=sigma_xi\n               lf_sigma(2,i,j,k)=sigma_eta\n               lf_sigma(3,i,j,k)=sigma_zeta\n'+marker,1)
bound='''    call sf_lf_bound(lf_alpha(1),lf_sigma(1,:,:,:),nx_local,ny_local,nz_local,overlap)
    call sf_lf_bound(lf_alpha(2),lf_sigma(2,:,:,:),nx_local,ny_local,nz_local,overlap)
    call sf_lf_bound(lf_alpha(3),lf_sigma(3,:,:,:),nx_local,ny_local,nz_local,overlap)
    ! Spatially frozen smooth LF bound; constants have identically zero dissipation.
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      fp(:,i,j,k)=.5d0*(invfhat(:,i,j,k)+lf_alpha(1)*ucons0(:,i,j,k))
      fm(:,i,j,k)=.5d0*(invfhat(:,i,j,k)-lf_alpha(1)*ucons0(:,i,j,k))
      sigma_eta=lf_alpha(2)*sign(1.d0,jaco(i,j,k))
      sigma_zeta=lf_alpha(3)*sign(1.d0,jaco(i,j,k))
      gp(:,i,j,k)=.5d0*(invghat(:,i,j,k)+sigma_eta*ucons0(:,i,j,k))
      gm(:,i,j,k)=.5d0*(invghat(:,i,j,k)-sigma_eta*ucons0(:,i,j,k))
      hp(:,i,j,k)=.5d0*(invhhat(:,i,j,k)+sigma_zeta*ucons0(:,i,j,k))
      hm(:,i,j,k)=.5d0*(invhhat(:,i,j,k)-sigma_zeta*ucons0(:,i,j,k))
    enddo
    enddo
    enddo
'''
t=t.replace('    call sf_halo_scalar(u,',bound+'    call sf_halo_scalar(u,',1)
for f in ['fp','fm']:t=t.replace(f'call sf_halo_vector({f},nx_local,ny_local,nz_local,overlap,0)',f'call sf_halo_vector({f},nx_local,ny_local,nz_local,overlap,1)')
for f in ['gp','gm','hp','hm']:t=t.replace(f'call sf_halo_vector({f},nx_local,ny_local,nz_local,overlap,0)',f'call sf_halo_vector({f},nx_local,ny_local,nz_local,overlap,-1)')
p.write_text(t,encoding='utf-8')

# Replace both ACTIVE geometric entries, retain only old implicit/preconditioner
# approximations for provenance. They are not differentiated residual entries.
p=src/'Calculate_Jaco.f90';t=p.read_text(encoding='utf-8')
start=t.lower().index('subroutine calculate_jaco\n');end=t.lower().index('end subroutine calculate_jaco',start)+len('end subroutine calculate_jaco')
adapter='''subroutine Calculate_Jaco
 use SF_Constant,only:overlap
 use SF_CFD_Global
 implicit none
 integer::i,j,k
'''+declarations.replace('ny_local','ny')+geo.replace('ny_local','ny')+'''
 if(AnalysisType==3)then
   shocknormalx_steady=shocknormalx;shocknormaly_steady=shocknormaly;shocknormalz_steady=shocknormalz
   shockxtau_steady=shockxtau
 endif
end subroutine Calculate_Jaco'''
t=t[:start]+adapter+t[end:]
start=t.lower().index('subroutine singular_calculate_jaco\n');end=t.lower().index('end subroutine singular_calculate_jaco',start)+len('end subroutine singular_calculate_jaco')
t=t[:start]+'''subroutine Singular_Calculate_Jaco
 call Calculate_Jaco
end subroutine Singular_Calculate_Jaco'''+t[end:]
p.write_text(t,encoding='utf-8')

# Active compilation and AD generation include the new primal, not its MPI wrappers.
p=src/'Makefile';t=p.read_text(encoding='utf-8');t=t.replace('Shared_Linear_Maps.o', 'Shared_GCL.o Shared_GCL_d.o Shared_GCL_Maps.o Shared_Linear_Maps.o',1)
t+='''
Shared_GCL.o: Shared_GCL.f90
\t$(FC) $(FLFLAGS) -c Shared_GCL.f90
Shared_GCL_d.o: Shared_GCL_d.f90
\t$(FC) $(FLFLAGS) -c Shared_GCL_d.f90
Shared_GCL_Maps.o: Shared_GCL_Maps.f90 Module_CFD.o Module_Parallel.o
\t$(FC) $(FLFLAGS) -c Shared_GCL_Maps.f90
''';p.write_text(t,encoding='utf-8')
p=root/'tools/regenerate_tangent.ps1';t=p.read_text(encoding='utf-8')
start=t.index("& 'E:\\Tools\\Python312\\python.exe'");end=t.index('$head=',start)
t=t[:start]+"# GCL primal is maintained directly. Never rerun the C01 source preparer here.\n"+t[end:]
t=t.replace('Unified_Primal.f90 Shared_Boundary.f90 >','Unified_Primal.f90 Shared_Boundary.f90 Shared_GCL.f90 >')
t=t.replace("@('Unified_Primal_d.f90','Shared_Boundary_d.f90')","@('Unified_Primal_d.f90','Shared_Boundary_d.f90','Shared_GCL_d.f90')")
t=t.replace("'Shared_Linear_Maps.f90','Unified_Primal_d.f90'","'Shared_Linear_Maps.f90','Shared_GCL.f90','Shared_GCL_Maps.f90','Shared_GCL_d.f90','Unified_Primal_d.f90'")
p.write_text(t,encoding='utf-8')
(root/'tools/gcl_flux_snippet.txt').write_text(bound,encoding='utf-8')
print('GCL conservative primal, active geometry adapters, smooth LF bounds and AD source list prepared.')
