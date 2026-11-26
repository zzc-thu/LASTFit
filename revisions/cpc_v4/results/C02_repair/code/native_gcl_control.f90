
program native_gcl
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global
 use,intrinsic::ieee_arithmetic
 implicit none
 integer::i,j,k,l,ig,kg,level,moving,nstep,step,iv,reg,uu,dtfactor
 real(8)::dr,dphi,rad,phi,eta0,nn(3),dn(3),un(3),dnormal(3),nlen,shape0,phase0,phase1
 real(8)::pi0,tstart,tend,dt,tnow,timecheck,hcheck,volweight,rrms(2),rmax(2),dummy(5)
 real(8)::fixed_state(5),spacetime(4),squared(5),maxima(5),sumw,allw
 real(8),allocatable::qold(:,:,:,:),rk1(:,:,:,:),rk2(:,:,:,:),rk3(:,:,:,:),rk4(:,:,:,:)
 real(8),allocatable::central(:,:,:,:),diagnostic(:,:,:,:),work1(:,:,:,:),work2(:,:,:,:),work3(:,:,:,:)
 real(8),allocatable::volume_time(:,:,:),volm2(:,:,:),volm1(:,:,:),volp1(:,:,:),volp2(:,:,:)
 real(8),allocatable::jacobian_time_error(:,:,:)
 character(120)::arg
 call MPI_Init(ierr)
 call MPI_Comm_rank(MPI_COMM_WORLD,MyId,ierr)
 call MPI_Comm_size(MPI_COMM_WORLD,NumProcess,ierr)
 If_parallel=NumProcess>1
 call get_command_argument(1,arg);read(arg,*)ModelType
 if(ModelType/=1)call MPI_Abort(MPI_COMM_WORLD,96,ierr)
 call get_command_argument(2,arg);read(arg,*)level
 call get_command_argument(3,arg);read(arg,*)moving
 dtfactor=1;call get_command_argument(4,arg)
 if(len_trim(arg)>0)read(arg,*)dtfactor
 nx=12*2**(level-1)
 if(ModelType==1)nx=nx+1
 ny=8*2**(level-1)+1;nz=12*2**(level-1)
 npx0=1;npz0=1
 if(NumProcess==4)then
 npx0=2;npz0=2
 endif
 call Parallel_SplitXZ
 Select_Scheme=5;AnalysisType=2
 gamma=1.4d0;mach_ref=6.d0;re_ref=1.d4;pr_ref=.72d0;csthlnd_ref=2.d0
 rho_inf=1.d0;u_inf=.4d0;v_inf=.03d0;w_inf=.02d0;p_inf=1.d0/(gamma*mach_ref**2)
 call utocv_cpg1(rho_inf,u_inf,v_inf,w_inf,p_inf,fixed_state,gamma)
 pi0=4.d0*atan(1.d0);tstart=.17d0;tend=.001d0;nstep=10*dtfactor;dt=tend/nstep
 dr=1.2d0/(nx-1)
 if(ModelType/=1)dr=1.2d0/nx
 dphi=2.d0*pi0/nz
 allocate(wallsx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsx=0.d0
 allocate(wallsy(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsy=0.d0
 allocate(wallsz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsz=0.d0
 allocate(wallsxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsxdxi=0.d0
 allocate(wallsydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsydxi=0.d0
 allocate(wallszdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallszdxi=0.d0
 allocate(wallsxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsxdzeta=0.d0
 allocate(wallsydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallsydzeta=0.d0
 allocate(wallszdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallszdzeta=0.d0
 allocate(wallnormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalx=0.d0
 allocate(wallnormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormaly=0.d0
 allocate(wallnormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalz=0.d0
 allocate(wallnormalxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalxdxi=0.d0
 allocate(wallnormalydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalydxi=0.d0
 allocate(wallnormalzdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalzdxi=0.d0
 allocate(wallnormalxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalxdzeta=0.d0
 allocate(wallnormalydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalydzeta=0.d0
 allocate(wallnormalzdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));wallnormalzdzeta=0.d0
 allocate(shockh(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockh=0.d0
 allocate(shockv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockv=0.d0
 allocate(shockhdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockhdxi=0.d0
 allocate(shockhdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockhdzeta=0.d0
 allocate(shockvdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockvdxi=0.d0
 allocate(shockvdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockvdzeta=0.d0
 allocate(shocknormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shocknormalx=0.d0
 allocate(shocknormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shocknormaly=0.d0
 allocate(shocknormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shocknormalz=0.d0
 allocate(shockxtau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockxtau=0.d0
 allocate(shockytau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockytau=0.d0
 allocate(shockztau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockztau=0.d0
 allocate(shockvn(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));shockvn=0.d0
 allocate(ax_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));ax_tau=0.d0
 allocate(ay_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));ay_tau=0.d0
 allocate(az_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));az_tau=0.d0
 allocate(shockh_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockh_total=0.d0
 allocate(shockhdxi_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockhdxi_total=0.d0
 allocate(shockhdzeta_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockhdzeta_total=0.d0
 allocate(shockv_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockv_total=0.d0
 allocate(shockvdxi_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockvdxi_total=0.d0
 allocate(shockvdzeta_total(1-overlap:nx_local+overlap,1-overlap:nz+overlap));shockvdzeta_total=0.d0
 allocate(x_grid(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));x_grid=0.d0
 allocate(y_grid(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));y_grid=0.d0
 allocate(z_grid(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));z_grid=0.d0
 allocate(dxdxi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxdxi=0.d0
 allocate(dydxi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dydxi=0.d0
 allocate(dzdxi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzdxi=0.d0
 allocate(dxdeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxdeta=0.d0
 allocate(dydeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dydeta=0.d0
 allocate(dzdeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzdeta=0.d0
 allocate(dxdzeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxdzeta=0.d0
 allocate(dydzeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dydzeta=0.d0
 allocate(dzdzeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzdzeta=0.d0
 allocate(dxidx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxidx=0.d0
 allocate(dxidy(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxidy=0.d0
 allocate(dxidz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxidz=0.d0
 allocate(detadx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));detadx=0.d0
 allocate(detady(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));detady=0.d0
 allocate(detadz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));detadz=0.d0
 allocate(dzetadx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzetadx=0.d0
 allocate(dzetady(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzetady=0.d0
 allocate(dzetadz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzetadz=0.d0
 allocate(nablaxi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));nablaxi=0.d0
 allocate(nablaeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));nablaeta=0.d0
 allocate(nablazeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));nablazeta=0.d0
 allocate(jaco(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));jaco=0.d0
 allocate(invjacodt(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invjacodt=0.d0
 allocate(dxidt(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dxidt=0.d0
 allocate(detadt(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));detadt=0.d0
 allocate(dzetadt(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dzetadt=0.d0
 allocate(heta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));heta=0.d0
 allocate(hetadxi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hetadxi=0.d0
 allocate(hetadeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hetadeta=0.d0
 allocate(hetadzeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hetadzeta=0.d0
 allocate(rho(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));rho=0.d0
 allocate(u(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));u=0.d0
 allocate(v(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));v=0.d0
 allocate(w(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));w=0.d0
 allocate(p(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));p=0.d0
 allocate(t(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));t=0.d0
 allocate(cs(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));cs=0.d0
 allocate(bigu_xi(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));bigu_xi=0.d0
 allocate(bigu_eta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));bigu_eta=0.d0
 allocate(bigu_zeta(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));bigu_zeta=0.d0
 allocate(x_grid_total(1-overlap:nx_local+overlap,ny,1-overlap:nz+overlap));x_grid_total=0.d0
 allocate(y_grid_total(1-overlap:nx_local+overlap,ny,1-overlap:nz+overlap));y_grid_total=0.d0
 allocate(z_grid_total(1-overlap:nx_local+overlap,ny,1-overlap:nz+overlap));z_grid_total=0.d0
 allocate(ucons0(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));ucons0=0.d0
 allocate(invf(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invf=0.d0
 allocate(invg(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invg=0.d0
 allocate(invh(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invh=0.d0
 allocate(invfhat(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invfhat=0.d0
 allocate(invghat(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invghat=0.d0
 allocate(invhhat(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invhhat=0.d0
 allocate(fp(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));fp=0.d0
 allocate(gp(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));gp=0.d0
 allocate(hp(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hp=0.d0
 allocate(fm(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));fm=0.d0
 allocate(gm(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));gm=0.d0
 allocate(hm(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hm=0.d0
 allocate(fpdxi(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));fpdxi=0.d0
 allocate(fmdxi(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));fmdxi=0.d0
 allocate(gpdeta(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));gpdeta=0.d0
 allocate(gmdeta(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));gmdeta=0.d0
 allocate(hpdzeta(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hpdzeta=0.d0
 allocate(hmdzeta(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));hmdzeta=0.d0
 allocate(invflux(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));invflux=0.d0
 allocate(dUcons0(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));dUcons0=0.d0

 call Parallel_Allocate
 allocate(qold,mold=ucons0);allocate(rk1,mold=ucons0);allocate(rk2,mold=ucons0)
 allocate(rk3,mold=ucons0);allocate(rk4,mold=ucons0)
 allocate(central,mold=ucons0);allocate(diagnostic,mold=ucons0)
 allocate(work1,mold=ucons0);allocate(work2,mold=ucons0);allocate(work3,mold=ucons0)
 central=0.d0;diagnostic=0.d0;work1=0.d0;work2=0.d0;work3=0.d0
 allocate(volume_time,mold=jaco);allocate(volm2,mold=jaco);allocate(volm1,mold=jaco)
 allocate(volp1,mold=jaco);allocate(volp2,mold=jaco);allocate(jacobian_time_error,mold=jaco)
 do k=1-overlap,nz_local+overlap
 kg=K_offset(npz)+k-1;phi=(kg-1)*dphi
 do i=1-overlap,nx_local+overlap
 ig=I_offset(npx)+i-1
 if(ModelType==1)then
 rad=-.6d0+(ig-1)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad;wallsz(i,k)=phi
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=dr;wallszdxi(i,k)=0.d0
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=0.d0;wallszdzeta(i,k)=dphi
 nn=[-1.d0,rad,0.d0];dn=[0.d0,dr,0.d0]
 else
 rad=(ig-.5d0)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad*cos(phi);wallsz(i,k)=2.d0*rad*sin(phi)
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=cos(phi)*dr;wallszdxi(i,k)=2.d0*sin(phi)*dr
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=-rad*sin(phi)*dphi;wallszdzeta(i,k)=2.d0*rad*cos(phi)*dphi
 nn=[-1.d0,rad*cos(phi),.5d0*rad*sin(phi)];dn=[0.d0,cos(phi)*dr,.5d0*sin(phi)*dr]
 endif
 ! Cartesian control: x=-H*eta, y=r, z=phi; uniform affine metrics.
 wallsx(i,k)=0.d0;wallsxdxi(i,k)=0.d0
 nn=[-1.d0,0.d0,0.d0];dn=0.d0
 nlen=sqrt(sum(nn**2));un=nn/nlen;dnormal=(dn-un*sum(un*dn))/nlen
 wallnormalx(i,k)=un(1);wallnormaly(i,k)=un(2);wallnormalz(i,k)=un(3)
 wallnormalxdxi(i,k)=dnormal(1);wallnormalydxi(i,k)=dnormal(2);wallnormalzdxi(i,k)=dnormal(3)
 dn=0.d0
 if(ModelType/=1)dn=[0.d0,-rad*sin(phi)*dphi,.5d0*rad*cos(phi)*dphi]
 dnormal=(dn-un*sum(un*dn))/nlen
 wallnormalxdzeta(i,k)=dnormal(1);wallnormalydzeta(i,k)=dnormal(2);wallnormalzdzeta(i,k)=dnormal(3)
 do j=1,ny
 eta0=real(j-1,8)/(ny-1)
 heta(i,j,k)=eta0
 hetadeta(i,j,k)=1.d0/(ny-1)
 enddo
 enddo
 enddo
 call set_geometry(tstart)
 if(minval(jaco(1:nx_local,:,1:nz_local))<=0.d0)call MPI_Abort(MPI_COMM_WORLD,91,ierr)
 if(.not.all(ieee_is_finite(jaco)))call MPI_Abort(MPI_COMM_WORLD,92,ierr)
 ! Independent five-point time derivative of the *computed* determinant.
 hcheck=1.d-4
 volume_time=invjacodt
 call set_geometry(tstart-2.d0*hcheck);volm2=1.d0/jaco
 call set_geometry(tstart-hcheck);volm1=1.d0/jaco
 call set_geometry(tstart+hcheck);volp1=1.d0/jaco
 call set_geometry(tstart+2.d0*hcheck);volp2=1.d0/jaco
 call set_geometry(tstart)
 jacobian_time_error=((volm2-8.d0*volm1+8.d0*volp1-volp2)/(12.d0*hcheck)-volume_time)*jaco
 call metric_diagnostics
 call uniform_state
 call evaluate_inviscid
 call sf_center_x(work1,invfhat,nx_local,ny,nz_local,overlap)
 call sf_center_y(work2,invghat,nx_local,ny,nz_local,overlap)
 call sf_center_z(work3,invhhat,nx_local,ny,nz_local,overlap)
 do k=1,nz_local
 do j=1,ny
 do i=1,nx_local
 central(:,i,j,k)=-(work1(:,i,j,k)+work2(:,i,j,k)+work3(:,i,j,k) &
                    +fixed_state*invjacodt(i,j,k))*jaco(i,j,k)
 enddo
 enddo
 enddo
 call emit_norms('uniform_split_rhs',dUcons0)
 call emit_norms('uniform_central_rhs',central)
 call emit_norms('metric_LF_dissipation',dUcons0-central)
 call emit_norms('volume_time_derivative_error',spread(jacobian_time_error,1,5))
 call dump_global('initial_rhs.bin',dUcons0)
 call uniform_state
 do step=1,nstep
 tnow=tstart+(step-1)*dt
 qold=ucons0
 call set_geometry(tnow);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk1=dUcons0
 ucons0=qold+.5d0*dt*rk1
 call set_geometry(tnow+.5d0*dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk2=dUcons0
 ucons0=qold+.5d0*dt*rk2
 call set_geometry(tnow+.5d0*dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk3=dUcons0
 ucons0=qold+dt*rk3
 call set_geometry(tnow+dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk4=dUcons0
 ucons0=qold+dt/6.d0*(rk1+2.d0*rk2+2.d0*rk3+rk4)
 call exact_boundaries
 if(.not.all(ieee_is_finite(ucons0(:,1:nx_local,:,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,93,ierr)
 enddo
 do l=1,5
 diagnostic(l,:,:,:)=ucons0(l,:,:,:)-fixed_state(l)
 enddo
 call emit_norms('integrated_uniform_drift',diagnostic)
 call dump_global('final_drift.bin',diagnostic)
 if(MyId==0)then
 open(newunit=uu,file='completed.json',status='replace')
 write(uu,'(a)')'{"native_completed":true}'
 close(uu)
 endif
 call MPI_Finalize(ierr)
 contains
 subroutine set_geometry(time)
 real(8),intent(in)::time
 real(8)::r0,ph,a1,a2
 integer::ii,kk,gi,gk
 do kk=1-overlap,nz_local+overlap
 gk=K_offset(npz)+kk-1;ph=(gk-1)*dphi
 do ii=1-overlap,nx_local+overlap
 gi=I_offset(npx)+ii-1
 if(ModelType==1)then
 r0=-.6d0+(gi-1)*dr
 shape0=1.d0
 a2=0.d0
 else
 r0=(gi-.5d0)*dr
 shape0=1.d0+.1d0*r0**2*cos(2.d0*ph)
 a2=.02d0*r0**3*cos(3.d0*ph)
 endif
 a1=.04d0
 shockh(ii,kk)=.2d0*shape0*(1.d0+moving*(a1*sin(2.d0*pi0*time)+a2*cos(2.d0*pi0*time)))
 shockv(ii,kk)=.2d0*shape0*moving*2.d0*pi0*(a1*cos(2.d0*pi0*time)-a2*sin(2.d0*pi0*time))
 enddo
 enddo
 call Calculate_Jaco
 end subroutine
 subroutine uniform_state
 integer::ll
 do ll=1,5
 ucons0(ll,:,:,:)=fixed_state(ll)
 enddo
 end subroutine
 subroutine exact_boundaries
 integer::ii,jj,kk,ll,gi
 do kk=1-overlap,nz_local+overlap
 do ii=1-overlap,nx_local+overlap
 gi=I_offset(npx)+ii-1
 do jj=1,ny
 if(jj==1 .or. jj==ny .or. gi>=nx .or. (ModelType==1 .and. gi<=1))then
 ucons0(:,ii,jj,kk)=fixed_state
 endif
 enddo
 enddo
 enddo
 end subroutine
 subroutine zero_boundary_rhs
 integer::ii,jj,kk,gi
 do kk=1,nz_local
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 do jj=1,ny
 if(jj==1 .or. jj==ny .or. gi==nx .or. (ModelType==1 .and. gi==1))dUcons0(:,ii,jj,kk)=0.d0
 enddo
 enddo
 enddo
 end subroutine
 subroutine evaluate_inviscid
 integer::i,j,k,l
 real(8)::sigma_xi,sigma_eta,sigma_zeta,cs_xi,cs_eta,cs_zeta
 real(8)::lf_sigma(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),lf_alpha(3)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
    do k=1-overlap, nz_local+overlap
        do j=1,ny
            do i=1-overlap, nx_local+overlap
               rho(i,j,k) = ucons0(1,i,j,k)
                 u(i,j,k) = ucons0(2,i,j,k)/ucons0(1,i,j,k)
                 v(i,j,k) = ucons0(3,i,j,k)/ucons0(1,i,j,k)
                 w(i,j,k) = ucons0(4,i,j,k)/ucons0(1,i,j,k)
                 p(i,j,k) = (gamma-1.d0)*(ucons0(5,i,j,k)-0.5d0*rho(i,j,k)*(u(i,j,k)**2.d0+v(i,j,k)**2.d0+w(i,j,k)**2.d0))
                 t(i,j,k) = gamma * mach_ref * mach_ref * p(i,j,k) / rho(i,j,k)
                cs(i,j,k) = sqrt(gamma * p(i,j,k) / rho(i,j,k))
                bigu_xi(i,j,k) = u(i,j,k)*  dxidx(i,j,k) &
                              &+ v(i,j,k)*  dxidy(i,j,k) &
                              &+ w(i,j,k)*  dxidz(i,j,k) + dxidt(i,j,k)
               bigu_eta(i,j,k) = u(i,j,k)* detadx(i,j,k) &
                              &+ v(i,j,k)* detady(i,j,k) &
                              &+ w(i,j,k)* detadz(i,j,k) + detadt(i,j,k)
              bigu_zeta(i,j,k) = u(i,j,k)* dzetadx(i,j,k) &
                              &+ v(i,j,k)* dzetady(i,j,k) &
                              &+ w(i,j,k)* dzetadz(i,j,k) + dzetadt(i,j,k)
                
               call utoflux_cpg3d1(rho(i,j,k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k),&
                                  &invf(1:5,i,j,k),invg(1:5,i,j,k),invh(1:5,i,j,k),gamma)

                cs_xi   = cs(i,j,k) * nablaxi(i,j,k)
                cs_eta  = cs(i,j,k) * nablaeta(i,j,k)
                cs_zeta = cs(i,j,k) * nablazeta(i,j,k)
                
                sigma_xi  =(sqrt( bigu_xi(i,j,k)*  bigu_xi(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_xi  *  cs_xi) + cs_xi)/jaco(i,j,k);
                
                sigma_eta =(sqrt( bigu_eta(i,j,k)* bigu_eta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_eta * cs_eta) + cs_eta)/jaco(i,j,k);

                sigma_zeta=(sqrt(bigu_zeta(i,j,k)*bigu_zeta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_zeta*cs_zeta) + cs_zeta)/jaco(i,j,k);
                              
               lf_sigma(1,i,j,k)=sigma_xi
               lf_sigma(2,i,j,k)=sigma_eta
               lf_sigma(3,i,j,k)=sigma_zeta
               do l=1,5
                   invfhat(l,i,j,k) = (invf(l,i,j,k) * dxidx(i,j,k) + &
                                       invg(l,i,j,k) * dxidy(i,j,k) + &
                                       invh(l,i,j,k) * dxidz(i,j,k) + &
                                     ucons0(l,i,j,k) * dxidt(i,j,k))/ jaco(i,j,k)
                   
                   invghat(l,i,j,k) = (invf(l,i,j,k) * detadx(i,j,k) + &
                                       invg(l,i,j,k) * detady(i,j,k) + &
                                       invh(l,i,j,k) * detadz(i,j,k) + &
                                     ucons0(l,i,j,k) * detadt(i,j,k))/jaco(i,j,k)
                   
                   invhhat(l,i,j,k) = (invf(l,i,j,k) * dzetadx(i,j,k) + &
                                       invg(l,i,j,k) * dzetady(i,j,k) + &
                                       invh(l,i,j,k) * dzetadz(i,j,k) + &
                                     ucons0(l,i,j,k) * dzetadt(i,j,k))/jaco(i,j,k)
                   
                   fp(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) + sigma_xi   * ucons0(l,i,j,k));
                   gp(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) + sigma_eta  * ucons0(l,i,j,k));
                   hp(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) + sigma_zeta * ucons0(l,i,j,k));
                   
                   fm(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) - sigma_xi   * ucons0(l,i,j,k));
                   gm(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) - sigma_eta  * ucons0(l,i,j,k));  
                   hm(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) - sigma_zeta * ucons0(l,i,j,k));
               
               enddo
            enddo
        enddo
    enddo

    
    
    call sf_lf_bound(lf_alpha(1),lf_sigma(1,:,:,:),nx_local,ny,nz_local,overlap)
    call sf_lf_bound(lf_alpha(2),lf_sigma(2,:,:,:),nx_local,ny,nz_local,overlap)
    call sf_lf_bound(lf_alpha(3),lf_sigma(3,:,:,:),nx_local,ny,nz_local,overlap)
    ! Spatially frozen smooth LF bound; constants have identically zero dissipation.
    do k=1-overlap,nz_local+overlap
    do j=1,ny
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
    call sf_halo_scalar(u,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(v,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(w,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(t,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(fp,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(fm,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(gp,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(gm,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(hp,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(hm,nx_local,ny,nz_local,overlap,-1)
    call sf_up_x(fpdxi,fp,nx_local,ny,nz_local,overlap)
    call sf_down_x(fmdxi,fm,nx_local,ny,nz_local,overlap)
    
    call sf_up_y(gpdeta,gp,nx_local,ny,nz_local,overlap)
    call sf_down_y(gmdeta,gm,nx_local,ny,nz_local,overlap)
    
    call sf_up_z(hpdzeta,hp,nx_local,ny,nz_local,overlap)
    call sf_down_z(hmdzeta,hm,nx_local,ny,nz_local,overlap)
    
    

 do k=1,nz_local
 do j=1,ny
 do i=1,nx_local
 dUcons0(:,i,j,k)=-(fpdxi(:,i,j,k)+fmdxi(:,i,j,k)+gpdeta(:,i,j,k)+gmdeta(:,i,j,k) &
                  +hpdzeta(:,i,j,k)+hmdzeta(:,i,j,k)+ucons0(:,i,j,k)*invjacodt(i,j,k))*jaco(i,j,k)
 enddo
 enddo
 enddo
 end subroutine
 subroutine metric_diagnostics
 real(8)::fld(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddy(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 integer::component,ll
 do component=1,4
 select case(component)
 case(1);fld=dxidx/jaco
 case(2);fld=dxidy/jaco
 case(3);fld=dxidz/jaco
 case(4);fld=dxidt/jaco
 end select
 call sf_grad_x(ddx,fld,nx_local,ny,nz_local,overlap)
 select case(component)
 case(1);fld=detadx/jaco
 case(2);fld=detady/jaco
 case(3);fld=detadz/jaco
 case(4);fld=detadt/jaco
 end select
 call sf_grad_y(ddy,fld,nx_local,ny,nz_local,overlap)
 select case(component)
 case(1);fld=dzetadx/jaco
 case(2);fld=dzetady/jaco
 case(3);fld=dzetadz/jaco
 case(4);fld=dzetadt/jaco
 end select
 call sf_grad_z(ddz,fld,nx_local,ny,nz_local,overlap)
 fld=(ddx+ddy+ddz)
 if(component==4)fld=fld+invjacodt
 fld=fld*jaco
 do ll=1,5
 diagnostic(ll,:,:,:)=fld
 enddo
 select case(component)
 case(1);call emit_norms('metric_identity_x',diagnostic)
 case(2);call emit_norms('metric_identity_y',diagnostic)
 case(3);call emit_norms('metric_identity_z',diagnostic)
 case(4);call emit_norms('time_GCL',diagnostic)
 end select
 enddo
 end subroutine
 subroutine emit_norms(name,field)
 character(*),intent(in)::name
 real(8),intent(in)::field(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::sums(3),maxs(3),weights(3),gsums(3),gmaxs(3),gweights(3),xx,et,volume0,normvalue
 integer::ii,jj,kk,gi,rr,uu0
 logical::chosen(3)
 sums=0.d0;maxs=0.d0;weights=0.d0
 do kk=1,nz_local
 do jj=1,ny
 et=real(jj-1,8)/(ny-1)
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 if(ModelType==1)then
 xx=-.6d0+(gi-1)*dr
 chosen(2)=abs(xx)<=.4d0 .and. et>=.2d0 .and. et<=.8d0
 chosen(3)=abs(xx)<=.15d0 .and. et>=.1d0 .and. et<=.9d0
 else
 xx=(gi-.5d0)*dr
 chosen(2)=xx>=.2d0 .and. xx<=1.d0 .and. et>=.2d0 .and. et<=.8d0
 chosen(3)=xx<=.2d0 .and. et>=.1d0 .and. et<=.9d0
 endif
 chosen(1)=.true.;volume0=1.d0/jaco(ii,jj,kk)
 normvalue=sum(field(:,ii,jj,kk)**2)/5.d0
 do rr=1,3
 if(chosen(rr))then
 sums(rr)=sums(rr)+normvalue*volume0
 weights(rr)=weights(rr)+volume0
 maxs(rr)=max(maxs(rr),maxval(abs(field(:,ii,jj,kk))))
 endif
 enddo
 enddo
 enddo
 enddo
 call MPI_Allreduce(sums,gsums,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(weights,gweights,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(maxs,gmaxs,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(.not.all(ieee_is_finite(gsums)))call MPI_Abort(MPI_COMM_WORLD,94,ierr)
 if(MyId==0)then
 open(newunit=uu0,file='metrics.csv',position='append',status='unknown')
 do rr=1,3
 write(uu0,'(a,",",i0,2(",",es24.16))')name,rr,sqrt(gsums(rr)/max(gweights(rr),tiny(1.d0))),gmaxs(rr)
 enddo
 close(uu0)
 endif
 end subroutine
 subroutine dump_global(filename,field)
 character(*),intent(in)::filename
 real(8),intent(in)::field(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),allocatable::local(:,:,:,:),global(:,:,:,:)
 integer::ii,kk,uu0
 allocate(local(5,nx,ny,nz),global(5,nx,ny,nz))
 local=0.d0
 ii=I_offset(npx);kk=K_offset(npz)
 local(:,ii:ii+nx_local-1,:,kk:kk+nz_local-1)=field(:,1:nx_local,:,1:nz_local)
 call MPI_Reduce(local,global,5*nx*ny*nz,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
 open(newunit=uu0,file=filename,access='stream',form='unformatted',status='replace')
 write(uu0)nx,ny,nz,global
 close(uu0)
 endif
 end subroutine
end program
