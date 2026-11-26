module native_fixture_eval
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global
 implicit none
 contains
subroutine evaluate(qin,hin,vin,force,rr,aa,qb)
 real(8),intent(in)::qin(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::hin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::rr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::qb(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::norms(3,1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 call sf_coupled_primal( &
 & qin, hin, vin, force(1,:,:,:), &
 & force(2,:,:,:), force(3,:,:,:), force(4,:,:,:), force(5,:,:,:), &
 & force(6,:,:,:), force(7,:,:,:), force(8,:,:,:), force(9,:,:,:), &
 & force(10,:,:,:), nx_local, ny, nz_local, &
 & overlap, gamma, mach_ref, re_ref, &
 & csthlnd_ref, pr_ref, laxfrismall, wallsx, &
 & wallsy, wallsz, wallsxdxi, wallsydxi, &
 & wallszdxi, wallsxdzeta, wallsydzeta, wallszdzeta, &
 & wallnormalx, wallnormaly, wallnormalz, wallnormalxdxi, &
 & wallnormalydxi, wallnormalzdxi, wallnormalxdzeta, wallnormalydzeta, &
 & wallnormalzdzeta, heta, hetadxi, hetadeta, &
 & hetadzeta, ModelType, npx, npx0, &
 & Select_Scheme, twall, rr, aa, &
 & norms(1,:,:), norms(2,:,:), norms(3,:,:), xt, &
 & qb, aux)
end subroutine
subroutine evaluate_d(qin,qind,hin,hind,vin,vind,force,forced,rr,rrd,aa,aad,qb,qbd)
 real(8),intent(in)::qin(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::hin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::rr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::qb(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::norms(3,1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::qind(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::hind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::forced(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::rrd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::aad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::qbd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normsd(3,1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::xtd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 call sf_coupled_primal_d( &
 & qin, qind, hin, hind, &
 & vin, vind, force(1,:,:,:), forced(1,:,:,:), &
 & force(2,:,:,:), forced(2,:,:,:), force(3,:,:,:), forced(3,:,:,:), &
 & force(4,:,:,:), forced(4,:,:,:), force(5,:,:,:), forced(5,:,:,:), &
 & force(6,:,:,:), forced(6,:,:,:), force(7,:,:,:), forced(7,:,:,:), &
 & force(8,:,:,:), forced(8,:,:,:), force(9,:,:,:), forced(9,:,:,:), &
 & force(10,:,:,:), forced(10,:,:,:), nx_local, ny, &
 & nz_local, overlap, gamma, mach_ref, &
 & re_ref, csthlnd_ref, pr_ref, laxfrismall, &
 & wallsx, wallsy, wallsz, wallsxdxi, &
 & wallsydxi, wallszdxi, wallsxdzeta, wallsydzeta, &
 & wallszdzeta, wallnormalx, wallnormaly, wallnormalz, &
 & wallnormalxdxi, wallnormalydxi, wallnormalzdxi, wallnormalxdzeta, &
 & wallnormalydzeta, wallnormalzdzeta, heta, hetadxi, &
 & hetadeta, hetadzeta, ModelType, npx, &
 & npx0, Select_Scheme, twall, rr, &
 & rrd, aa, aad, norms(1,:,:), &
 & normsd(1,:,:), norms(2,:,:), normsd(2,:,:), norms(3,:,:), &
 & normsd(3,:,:), xt, xtd, qb, &
 & qbd, aux)
end subroutine
end module

program native_taylor
 use native_fixture_eval
 use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update
 use Runge_Kutta_4,only:IncreamentRK4_unsteady
 use, intrinsic::ieee_arithmetic
 implicit none
 integer::i,j,k,l,ig,kg,idir,istep,high,reg,outunit
 real(8)::rad,phi,dr,dp,eta0,nn(3),dn(3),unitn(3),nlen,der(3),yy,zz,rrho,pp,vel(3),a
 real(8)::local(12),total(12),counts(12),ncounts(12),nr(12),er0(12),er1(12),e0(12)
 real(8)::ycoord,zcoord,profile,equivalence(2)
 character(100)::arg
 real(8),allocatable::q(:,:,:,:),h(:,:),vsh(:,:),force(:,:,:,:),qd(:,:,:,:),hd(:,:),vd(:,:)
 real(8),allocatable::forced(:,:,:,:),r0(:,:,:,:),rt(:,:,:,:),rdt(:,:,:,:),adummy(:,:)
 real(8),allocatable::a0(:,:),at(:,:),adt(:,:),qb0(:,:,:,:),qbt(:,:,:,:),qbd(:,:,:,:)
 call Parallel_Initilize
 call get_command_argument(1,arg);read(arg,*) ModelType
 call get_command_argument(2,arg);read(arg,*) high
 Select_Scheme=5
 call get_command_argument(3,arg)
 if(len_trim(arg)>0)read(arg,*)Select_Scheme
 nx=24;ny=17;nz=16
 if(ModelType == 1) nx=25
 npx0=1;npz0=1
 if(NumProcess == 2) npx0=2
 if(NumProcess == 4)then
 npx0=2;npz0=2
 endif
 call Parallel_SplitXZ
 ! Allocate the LNS fields as well as the always-present RK work arrays.
 AnalysisType=3
 gamma=1.4d0;mach_ref=6.d0;re_ref=1.d4;pr_ref=.72d0;csthlnd_ref=2.d0
 twall=2.d0
 call get_command_argument(4,arg)
 if(len_trim(arg)>0)read(arg,*)twall
 rho_inf=1.d0;u_inf=1.d0;v_inf=0.d0;w_inf=0.d0;p_inf=1.d0/(gamma*mach_ref**2)
 cp_ref=1.d0/((gamma-1.d0)*mach_ref**2)
 call Initilize_SFSolver
 call Parallel_Allocate
 allocate(q,mold=ucons0);allocate(qd,mold=q);allocate(r0,mold=q);allocate(rt,mold=q);allocate(rdt,mold=q)
 allocate(qb0,mold=q);allocate(qbt,mold=q);allocate(qbd,mold=q)
 allocate(h,mold=shockh);allocate(hd,mold=h);allocate(vsh,mold=h);allocate(vd,mold=h)
 allocate(a0,mold=h);allocate(at,mold=h);allocate(adt,mold=h);allocate(adummy,mold=h)
 allocate(force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap))
 allocate(forced,mold=force)
 dr=.05d0;dp=8.d0*atan(1.d0)/nz
 do k=1-overlap,nz_local+overlap
 kg=K_offset(npz)+k-1;phi=(kg-1)*dp
 do i=1-overlap,nx_local+overlap
 ig=I_offset(npx)+i-1
 if(ModelType == 1)then
 rad=(ig-(nx+1)/2)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad;wallsz(i,k)=(kg-1)*.05d0
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=dr;wallszdxi(i,k)=0.d0
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=0.d0;wallszdzeta(i,k)=.05d0
 nn=[-1.d0,rad,0.d0];dn=[0.d0,dr,0.d0]
 else
 rad=(ig-.5d0)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad*cos(phi);wallsz(i,k)=2.d0*rad*sin(phi)
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=cos(phi)*dr;wallszdxi(i,k)=2.d0*sin(phi)*dr
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=-rad*sin(phi)*dp;wallszdzeta(i,k)=2.d0*rad*cos(phi)*dp
 nn=[-1.d0,rad*cos(phi),.5d0*rad*sin(phi)];dn=[0.d0,cos(phi)*dr,.5d0*sin(phi)*dr]
 endif
 nlen=sqrt(sum(nn**2));unitn=nn/nlen;der=(dn-unitn*sum(unitn*dn))/nlen
 wallnormalx(i,k)=unitn(1);wallnormaly(i,k)=unitn(2);wallnormalz(i,k)=unitn(3)
 wallnormalxdxi(i,k)=der(1);wallnormalydxi(i,k)=der(2);wallnormalzdxi(i,k)=der(3)
 if(ModelType == 1)then
 dn=0.d0
 else
 dn=[0.d0,-rad*sin(phi)*dp,.5d0*rad*cos(phi)*dp]
 endif
 der=(dn-unitn*sum(unitn*dn))/nlen
 wallnormalxdzeta(i,k)=der(1);wallnormalydzeta(i,k)=der(2);wallnormalzdzeta(i,k)=der(3)
 yy=wallsy(i,k);zz=wallsz(i,k)
 h(i,k)=.2d0*(1.d0+.02d0*yy**2+.01d0*zz**2)
 vsh(i,k)=.002d0*(1.d0+.1d0*yy**2+.03d0*zz**2)
 do j=1,ny
 eta0=real(j-1,8)/(ny-1)
 heta(i,j,k)=eta0;hetadeta(i,j,k)=1.d0/(ny-1);hetadxi(i,j,k)=0.d0;hetadzeta(i,j,k)=0.d0
 rrho=3.d0+.1d0*yy+.02d0*zz+.03d0*eta0
 pp=.6d0+.01d0*yy+.005d0*zz+.02d0*eta0
 vel=[.05d0+.12d0*eta0,.03d0*yy,.02d0*zz]
 if(high == 1)vel(1)=3.d0+.12d0*eta0
 if(ModelType == 1)vel(3)=0.d0
 q(1,i,j,k)=rrho;q(2:4,i,j,k)=rrho*vel
 q(5,i,j,k)=pp/(gamma-1.d0)+.5d0*rrho*sum(vel**2)
 force(1,i,j,k)=rho_inf;force(2,i,j,k)=u_inf;force(3,i,j,k)=v_inf
 force(4,i,j,k)=w_inf;force(5,i,j,k)=p_inf;force(6:10,i,j,k)=0.d0
 enddo
 enddo
 enddo
 call evaluate(q,h,vsh,force,r0,a0,qb0)
 if(.not.all(ieee_is_finite(r0(:,1:nx_local,:,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,81,ierr)
 if(.not.all(ieee_is_finite(a0(1:nx_local,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,82,ierr)
 call dump_global('base.bin',r0,a0)
 ! Independent corrected dd59 implementation, not another call to the shared core.
 ucons0=q;shockh=h;shockv=vsh
 rho_free=force(1,:,:,:);u_free=force(2,:,:,:);v_free=force(3,:,:,:);w_free=force(4,:,:,:);p_free=force(5,:,:,:)
 rho_pert_tau=force(6,:,:,:);u_pert_tau=force(7,:,:,:);v_pert_tau=force(8,:,:,:)
 w_pert_tau=force(9,:,:,:);p_pert_tau=force(10,:,:,:)
 AnalysisType=2
 call Calculate_Jaco
 call Update_Variables_reference
 call Calculate_Flux_reference
 call ShockAC_reference
 call norms_of(dUcons0-r0,shockac-a0,ucons0-qb0,e0)
 if(myid == 0)then
 open(newunit=outunit,file='equivalence.csv',status='replace')
 write(outunit,'(a)')'kind,region,rms'
 do reg=1,12
 write(outunit,'(a,",",i0,",",es24.16)')'corrected_dd59',reg,e0(reg)
 enddo
 endif
 call Calculate_Flux
 call norms_of(dUcons0-r0,shockac-a0,ucons0-qb0,e0)
 if(myid == 0)then
 do reg=1,12
 write(outunit,'(a,",",i0,",",es24.16)')'production_entry',reg,e0(reg)
 enddo
 close(outunit)
 endif
 call branch_coverage
 call outlet_contract
 call polar_contract
 if(myid == 0)then
 open(newunit=outunit,file='taylor.csv',status='replace')
 write(outunit,'(a)')'model,high,ranks,direction,step,region,reserved,a,E0_AD,E1,E2,J_norm'
 endif
 do idir=1,5
 qd=0.d0;hd=0.d0;vd=0.d0;forced=0.d0
 do k=1-overlap,nz_local+overlap
 do i=1-overlap,nx_local+overlap
 yy=wallsy(i,k);zz=wallsz(i,k)
 profile=1.d0+.1d0*yy+.03d0*zz+.02d0*yy*zz
 if(idir == 2 .or. idir == 4)hd(i,k)=.002d0*profile
 if(idir == 3 .or. idir == 4)vd(i,k)=.001d0*profile
 do j=1,ny
 eta0=real(j-1,8)/(ny-1)
 if(idir == 1 .or. idir == 4)then
 qd(:,i,j,k)=.01d0*profile*[1.d0,.2d0,.1d0,.05d0,2.d0]*(1.d0+.1d0*eta0)
 endif
 if(idir == 5)then
 forced(:,i,j,k)=10.d0*profile*[.005d0,.002d0,.0002d0,.0001d0,.0003d0, &
                         .01d0,.004d0,.0004d0,.0002d0,.0006d0]
 endif
 enddo
 enddo
 enddo
 ! Deliberately inconsistent ghost seeds: the true linear communication maps
 ! must overwrite internal, periodic and cross-pole ghosts from their owners.
 do k=1-overlap,nz_local+overlap
 do i=1-overlap,nx_local+overlap
 if(i < 1 .or. i > nx_local .or. k < 1 .or. k > nz_local)then
 qd(:,i,:,k)=.073d0
 hd(i,k)=.021d0;vd(i,k)=-.031d0
 endif
 enddo
 enddo
 call evaluate_d(q,qd,h,hd,vsh,vd,force,forced,rt,rdt,at,adt,qbt,qbd)
 if(idir == 4)call dump_global('joint_jvp.bin',rdt,adt)
 call norms_of(rt-r0,at-a0,qbt-qb0,e0)
 call norms_of(rdt,adt,qbd,nr)
 if(idir == 4 .or. idir == 5)call check_lns_entry
 do istep=0,7
 a=10.d0**(-istep)
 call evaluate(q+a*qd,h+a*hd,vsh+a*vd,force+a*forced,rt,at,qbt)
 call norms_of(rt-r0,at-a0,qbt-qb0,er0)
 call norms_of(rt-r0-a*rdt,at-a0-a*adt,qbt-qb0-a*qbd,er1)
 if(myid == 0)then
 do reg=1,12
 write(outunit,'(6(i0,","),i0,5(",",es24.16))')ModelType,high,NumProcess,idir,istep,reg,0,a,e0(reg),er0(reg),er1(reg),nr(reg)
 enddo
 endif
 enddo
 enddo
 if(myid == 0)close(outunit)
 call stage_smoke
 call MPI_Finalize(ierr)
 contains
 subroutine dump_global(filename,rf,af)
 character(*),intent(in)::filename
 real(8),intent(in)::rf(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::af(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),allocatable::full(:,:,:,:),received(:,:,:,:),asurf(:,:),areceived(:,:)
 integer::ix0,kz0,uu
 allocate(full(5,nx,ny,nz),received(5,nx,ny,nz),asurf(nx,nz),areceived(nx,nz))
 full=0.d0;asurf=0.d0;ix0=I_offset(npx);kz0=K_offset(npz)
 full(:,ix0:ix0+nx_local-1,:,kz0:kz0+nz_local-1)=rf(:,1:nx_local,:,1:nz_local)
 asurf(ix0:ix0+nx_local-1,kz0:kz0+nz_local-1)=af(1:nx_local,1:nz_local)
 call MPI_Reduce(full,received,5*nx*ny*nz,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 call MPI_Reduce(asurf,areceived,nx*nz,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 if(myid == 0)then
 open(newunit=uu,file=filename,access='stream',form='unformatted',status='replace')
 write(uu)nx,ny,nz,received,areceived
 close(uu)
 endif
 end subroutine
 subroutine check_lns_entry
 real(8)::lr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ld(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::lq(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::lqd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::la(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::lad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::sn(4,1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),errors(12)
 integer::ii,jj,kk,uu
 Ucons0_steady=qb0;shockh_steady=h;shockv_steady=vsh
 rho_free=force(1,:,:,:)+forced(1,:,:,:);u_free=force(2,:,:,:)+forced(2,:,:,:)
 v_free=force(3,:,:,:)+forced(3,:,:,:);w_free=force(4,:,:,:)+forced(4,:,:,:)
 p_free=force(5,:,:,:)+forced(5,:,:,:)
 rho_pert_tau=forced(6,:,:,:);u_pert_tau=forced(7,:,:,:);v_pert_tau=forced(8,:,:,:)
 w_pert_tau=forced(9,:,:,:);p_pert_tau=forced(10,:,:,:)
 call evaluate_d(qb0,qd,h,hd,vsh,vd,force,forced,lr,ld,la,lad,lq,lqd)
 call LNS_Solver_RHS(qd,hd,vd,rt,at,adummy,0,sn(1,:,:),sn(2,:,:),sn(3,:,:),sn(4,:,:))
 call norms_of(rt-ld,at-lad,qbt-qbt,errors)
 do kk=1-overlap,nz_local+overlap
 do jj=1,ny
 do ii=1-overlap,nx_local+overlap
 rho0(ii,jj,kk)=qb0(1,ii,jj,kk)
 u0(ii,jj,kk)=qb0(2,ii,jj,kk)/rho0(ii,jj,kk)
 v0(ii,jj,kk)=qb0(3,ii,jj,kk)/rho0(ii,jj,kk)
 w0(ii,jj,kk)=qb0(4,ii,jj,kk)/rho0(ii,jj,kk)
 p0(ii,jj,kk)=(gamma-1.d0)*(qb0(5,ii,jj,kk)-sum(qb0(2:4,ii,jj,kk)**2)/(2.d0*rho0(ii,jj,kk)))
 t0(ii,jj,kk)=gamma*mach_ref**2*p0(ii,jj,kk)/rho0(ii,jj,kk)
 enddo
 enddo
 enddo
 LNS_CVp0=qd
 call LNS_BC_update(hd,vd,0)
 call norms_of(rt-ld,at-lad,LNS_CVp0-lqd,errors)
 if(myid == 0)then
 open(newunit=uu,file='lns_entry.csv',position='append',status='unknown')
 write(uu,'(i0,3(",",es24.16))')idir,errors(1),errors(5),errors(7)
 close(uu)
 endif
 if(maxval(errors) > 1.d-9)call MPI_Abort(MPI_COMM_WORLD,86,ierr)
 end subroutine
 subroutine stage_smoke
 integer::uu
 real(8)::smin(3),smax(3),gmin(3),gmax(3)
 ucons0=q;shockh=h;shockv=vsh
 rho_free=rho_inf;u_free=u_inf;v_free=v_inf;w_free=w_inf;p_free=p_inf
 rho_pert_tau=0.d0;u_pert_tau=0.d0;v_pert_tau=0.d0;w_pert_tau=0.d0;p_pert_tau=0.d0
 AnalysisType=2;Iteration=1;dt0=1.d-8;epsilon=1.d-5;k_infty=15.d0;c_inf=7.d0/6.d0;Pert_Type=1
 call Calculate_Jaco
 call Update_Variables
 call IncreamentRK4_unsteady
 if(.not.all(ieee_is_finite(ucons0(:,1:nx_local,:,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,87,ierr)
 if(.not.all(ieee_is_finite(shockh(1:nx_local,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,88,ierr)
 if(.not.all(ieee_is_finite(shockv(1:nx_local,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,89,ierr)
 smin=[minval(ucons0(1,1:nx_local,:,1:nz_local)),minval(shockh(1:nx_local,1:nz_local)),minval(shockv(1:nx_local,1:nz_local))]
 smax=[maxval(ucons0(1,1:nx_local,:,1:nz_local)),maxval(shockh(1:nx_local,1:nz_local)),maxval(shockv(1:nx_local,1:nz_local))]
 call MPI_Allreduce(smin,gmin,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(smax,gmax,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(myid == 0)then
 open(newunit=uu,file='stage_smoke.csv',status='replace')
 write(uu,'(a)')'rho_min,H_min,V_min,rho_max,H_max,V_max'
 write(uu,'(*(es24.16,:,","))')gmin,gmax
 close(uu)
 endif
 end subroutine
 subroutine polar_contract
 real(8)::f(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::g(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::fx(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::dfx(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::radial,angle,expectf,expectg,err(2),gerr(2),legacy_gap,gap,r6(5),closed
 integer::ii,kk,jj,gi,gk,uu
 if(ModelType == 1)return
 f=-999.d0;g=-999.d0
 do kk=1,nz_local
 gk=K_offset(npz)+kk-1;angle=(gk-1)*dp
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1;radial=gi-.5d0
 f(ii,:,kk)=.01d0*radial**2+.2d0*radial*cos(angle)+.3d0*radial*sin(angle)
 g(ii,:,kk)=.02d0*radial+.2d0*cos(angle)+.3d0*sin(angle)
 enddo
 enddo
 call sf_halo_scalar(f,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(g,nx_local,ny,nz_local,overlap,-1)
 err=0.d0
 if(npx == 0)then
 do kk=1,nz_local
 gk=K_offset(npz)+kk-1;angle=(gk-1)*dp
 do ii=1-overlap,0
 radial=ii-.5d0
 expectf=.01d0*radial**2+.2d0*radial*cos(angle)+.3d0*radial*sin(angle)
 expectg=.02d0*radial+.2d0*cos(angle)+.3d0*sin(angle)
 err(1)=max(err(1),maxval(abs(f(ii,:,kk)-expectf)))
 err(2)=max(err(2),maxval(abs(g(ii,:,kk)-expectg)))
 enddo
 enddo
 endif
 call MPI_Allreduce(err,gerr,2,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 ! Native production stencil versus the old one-sided primal closure at pole.
 do kk=1-overlap,nz_local+overlap
 do ii=1-overlap,nx_local+overlap
 gi=I_offset(npx)+ii-1
 fx(:,ii,:,kk)=(gi-.5d0)**6
 enddo
 enddo
 call sf_halo_vector(fx,nx_local,ny,nz_local,overlap,1)
 call sf_up_x(dfx,fx,nx_local,ny,nz_local,overlap)
 gap=0.d0
 if(npx == 0)then
 do ii=1,5
 r6(ii)=(ii-.5d0)**6
 enddo
 closed=(-125.d0*r6(1)+240.d0*r6(2)-180.d0*r6(3)+80.d0*r6(4)-15.d0*r6(5))/60.d0
 gap=abs(dfx(1,1,2,1)-closed)
 endif
 call MPI_Allreduce(gap,legacy_gap,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(myid == 0)then
 open(newunit=uu,file='polar_contract.csv',status='replace')
 write(uu,'(a)')'even_half_turn_max_error,odd_half_turn_max_error,legacy_one_sided_stencil_gap'
 write(uu,'(*(es24.16,:,","))')gerr,legacy_gap
 close(uu)
 endif
 if(maxval(gerr) > 1.d-12 .or. legacy_gap < 1.d-3)call MPI_Abort(MPI_COMM_WORLD,85,ierr)
 end subroutine
 subroutine branch_coverage
 real(8)::mn,xiabs,lo(4),hi(4),glo(4),ghi(4),nb(3),gb(3)
 integer::ii,jj,kk,uu
 lo=huge(1.d0);hi=-huge(1.d0);nb=0.d0
 do kk=1,nz_local
 do jj=2,ny-1
 do ii=1,nx_local
 xiabs=abs(bigu_xi(ii,jj,kk));lo(1)=min(lo(1),xiabs);hi(1)=max(hi(1),xiabs)
 if(xiabs < 1.d-12)nb(3)=nb(3)+1.d0
 if(I_offset(npx)+ii-1 == nx)then
 mn=bigu_xi(ii,jj,kk)/(nablaxi(ii,jj,kk)*cs(ii,jj,kk))
 lo(2)=min(lo(2),mn);hi(2)=max(hi(2),mn)
 if(mn < 1.d0)then
 nb(1)=nb(1)+1.d0
 else
 nb(2)=nb(2)+1.d0
 endif
 endif
 lo(3)=min(lo(3),abs(jaco(ii,jj,kk)));hi(3)=max(hi(3),abs(jaco(ii,jj,kk)))
 lo(4)=min(lo(4),rho(ii,jj,kk),p(ii,jj,kk));hi(4)=max(hi(4),rho(ii,jj,kk),p(ii,jj,kk))
 enddo
 enddo
 enddo
 call MPI_Allreduce(lo,glo,4,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(hi,ghi,4,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(nb,gb,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 if(myid == 0)then
 open(newunit=uu,file='coverage.csv',status='replace')
 write(uu,'(a)')'min_abs_Uxi,max_abs_Uxi,min_Mn_outlet,max_Mn_outlet,min_abs_J,max_abs_J,min_rho_or_p,max_rho_or_p,subsonic_points,supersonic_points,zero_Uxi_points'
 write(uu,'(*(es24.16,:,","))')glo(1),ghi(1),glo(2),ghi(2),glo(3),ghi(3),glo(4),ghi(4),gb
 close(uu)
 endif
 end subroutine
 subroutine outlet_contract
 real(8)::outx(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::expected(5),target,localerr(6),err(6),legacy_nonzero,c0,p0test,u0test
 integer::ii,jj,kk,uu
 localerr=0.d0
 jaco=1.d0;dxidx=1.d0;dxidy=0.d0;dxidz=0.d0;dxidt=0.d0
 rho=2.d0;u=.1d0;v=.03d0;w=-.02d0;p=p_inf;cs=sqrt(gamma*p/rho)
 fpdxi=0.d0;fmdxi=0.d0
 invf=0.d0;invg=0.d0;invh=0.d0;ucons0=0.d0
 call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh,dxidx,dxidy,dxidz,dxidt, &
 fpdxi,fmdxi,nx_local,ny,nz_local,overlap,gamma,mach_ref,npx,npx0,outx)
 localerr(1)=maxval(abs(outx(:,1:nx_local,:,1:nz_local)))
 call SOLVE_LD_outflow_baseline
 if(npx == npx0-1)localerr(4)=maxval(abs(invFhatdxi_new(:,nx_local,2:ny-1,1:nz_local)))
 p=p_inf+.01d0;cs=sqrt(gamma*p/rho);c0=sqrt(gamma*(p_inf+.01d0)/2.d0)
 call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh,dxidx,dxidy,dxidz,dxidt, &
 fpdxi,fmdxi,nx_local,ny,nz_local,overlap,gamma,mach_ref,npx,npx0,outx)
 target=.25d0*(1.d0-(.1d0/c0)**2)*.01d0/(2.d0*c0)
 expected=2.d0/(2.d0*c0)*[1.d0,.1d0-c0,.03d0,-.02d0, &
 .5d0*(.1d0**2+.03d0**2+.02d0**2)+c0**2/(gamma-1.d0)-c0*.1d0]*target
 if(npx == npx0-1)then
 do kk=1,nz_local
 do jj=2,ny-1
 localerr(2)=max(localerr(2),maxval(abs(outx(:,nx_local,jj,kk)-expected)))
 enddo
 enddo
 endif
 u=2.d0*cs;fpdxi=.0123d0;fmdxi=-.0034d0
 call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh,dxidx,dxidy,dxidz,dxidt, &
 fpdxi,fmdxi,nx_local,ny,nz_local,overlap,gamma,mach_ref,npx,npx0,outx)
 localerr(3)=maxval(abs(outx(:,1:nx_local,:,1:nz_local)-.0089d0))
 ! Euler eigenvectors use physical velocity; branch and pressure target use ALE speed.
 ! Physical Mach=2, relative Mach=0.5 due to a nonunit metric and mesh shift.
 dxidx=2.d0;dxidt=-3.d0*c0;u=2.d0*c0;fpdxi=0.d0;fmdxi=0.d0
 call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh,dxidx,dxidy,dxidz,dxidt, &
 fpdxi,fmdxi,nx_local,ny,nz_local,overlap,gamma,mach_ref,npx,npx0,outx)
 target=.25d0*(1.d0-.5d0**2)*.01d0/(2.d0*c0)
 expected=2.d0/(2.d0*c0)*[1.d0,2.d0*c0-c0,.03d0,-.02d0, &
 .5d0*((2.d0*c0)**2+.03d0**2+.02d0**2)+c0**2/(gamma-1.d0)-c0*(2.d0*c0)]*target
 if(npx==npx0-1)then
 do kk=1,nz_local
 do jj=2,ny-1
 localerr(5)=max(localerr(5),maxval(abs(outx(:,nx_local,jj,kk)-expected)))
 enddo
 enddo
 endif
 ! Physical Mach=0.5 but relative Mach=1.5: every outgoing characteristic passes.
 u=.5d0*c0;dxidt=2.d0*c0;fpdxi=.0123d0;fmdxi=-.0034d0
 call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh,dxidx,dxidy,dxidz,dxidt, &
 fpdxi,fmdxi,nx_local,ny,nz_local,overlap,gamma,mach_ref,npx,npx0,outx)
 localerr(6)=maxval(abs(outx(:,1:nx_local,:,1:nz_local)-.0089d0))
 call MPI_Allreduce(localerr,err,6,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(myid == 0)then
 open(newunit=uu,file='outlet_contract.csv',status='replace')
 write(uu,'(a)')'equilibrium_max_abs,relaxation_max_error,supersonic_pass_through_max_error,baseline_equilibrium_violation,ALE_relaxation_max_error,ALE_supersonic_pass_through_max_error'
 write(uu,'(*(es24.16,:,","))')err
 close(uu)
 endif
 if(maxval(err(1:3)) > 1.d-12 .or. maxval(err(5:6)) > 1.d-12 .or. err(4) < 1.d-6)call MPI_Abort(MPI_COMM_WORLD,84,ierr)
 end subroutine
 subroutine norms_of(rfield,afield,qfield,result)
 real(8),intent(in)::rfield(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::afield(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::qfield(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::result(12)
 integer::ii,jj,kk,ll,gi
 local=0.d0;counts=0.d0
 do kk=1,nz_local
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 do jj=1,ny
 local(1)=local(1)+sum(rfield(:,ii,jj,kk)**2);counts(1)=counts(1)+5
 if(gi == nx)then
 local(2)=local(2)+sum(rfield(:,ii,jj,kk)**2);counts(2)=counts(2)+5
 endif
 if(gi <= 3)then
 local(3)=local(3)+sum(rfield(:,ii,jj,kk)**2);counts(3)=counts(3)+5
 endif
 if(jj == 1)then
 local(4)=local(4)+sum(rfield(:,ii,jj,kk)**2);counts(4)=counts(4)+5
 endif
 local(7)=local(7)+sum(qfield(:,ii,jj,kk)**2);counts(7)=counts(7)+5
 do ll=1,5
 local(7+ll)=local(7+ll)+rfield(ll,ii,jj,kk)**2;counts(7+ll)=counts(7+ll)+1
 enddo
 enddo
 local(5)=local(5)+afield(ii,kk)**2;counts(5)=counts(5)+1
 if(gi <= 3)then
 local(6)=local(6)+afield(ii,kk)**2;counts(6)=counts(6)+1
 endif
 enddo
 enddo
 call MPI_Allreduce(local,total,12,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(counts,ncounts,12,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 result=sqrt(total/max(ncounts,1.d0))
 if(.not.all(ieee_is_finite(result)))call MPI_Abort(MPI_COMM_WORLD,83,ierr)
 end subroutine
end program
