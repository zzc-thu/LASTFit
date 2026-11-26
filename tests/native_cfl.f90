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

program native_cfl
 use native_fixture_eval
 use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update
 use Runge_Kutta_4,only:IncreamentRK4_unsteady
 use, intrinsic::ieee_arithmetic
 implicit none
 real(8)::cfl_local(5),cfl_global(5),cfl_min(5),stable_cfl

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
 ucons0=q;shockh=h;shockv=vsh;AnalysisType=2
 rho_free=force(1,:,:,:);u_free=force(2,:,:,:);v_free=force(3,:,:,:);w_free=force(4,:,:,:);p_free=force(5,:,:,:)
 rho_pert_tau=0.d0;u_pert_tau=0.d0;v_pert_tau=0.d0;w_pert_tau=0.d0;p_pert_tau=0.d0
 call Calculate_Flux
 CFL_Start=.15d0;CFL_End=.15d0;StepChangeCFLStart=100;StepChangeCFL=10
 call Calculate_TimeSteps(1)
 stable_cfl=CFL
 cfl_local(1)=maxval(Rds_Max(1:nx_local,:,1:nz_local))
 cfl_local(2)=minval(Rds_Xi(1:nx_local,:,1:nz_local)-abs(BigU_Xi(1:nx_local,:,1:nz_local)) &
                 -Cs(1:nx_local,:,1:nz_local)*nablaxi(1:nx_local,:,1:nz_local))
 cfl_local(3)=minval(Rds_Eta(1:nx_local,:,1:nz_local)-abs(BigU_Eta(1:nx_local,:,1:nz_local)) &
                 -Cs(1:nx_local,:,1:nz_local)*nablaeta(1:nx_local,:,1:nz_local))
 cfl_local(4)=minval(Rds_Zeta(1:nx_local,:,1:nz_local)-abs(BigU_Zeta(1:nx_local,:,1:nz_local)) &
                 -Cs(1:nx_local,:,1:nz_local)*nablazeta(1:nx_local,:,1:nz_local))
 cfl_local(5)=DT0
 call MPI_Allreduce(cfl_local,cfl_global,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(cfl_local,cfl_min,5,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
 if(.not.all(ieee_is_finite(cfl_global)))call MPI_Abort(MPI_COMM_WORLD,97,ierr)
 if(cfl_min(5)<=0.d0 .or. abs(cfl_global(5)-cfl_min(5))>1.d-14)call MPI_Abort(MPI_COMM_WORLD,98,ierr)
 if(abs(DT0*cfl_global(1)-stable_cfl)>1.d-12)call MPI_Abort(MPI_COMM_WORLD,99,ierr)
 if(minval(cfl_min(2:4)) < -1.d-12)call MPI_Abort(MPI_COMM_WORLD,100,ierr)
 call Calculate_CFL
 cfl_local(1)=CFL
 call MPI_Allreduce(cfl_local(1),cfl_global(1),1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(abs(cfl_global(1)-stable_cfl)>1.d-12)call MPI_Abort(MPI_COMM_WORLD,101,ierr)
 if(myid==0)then
 open(newunit=outunit,file='cfl_contract.csv',status='replace')
 write(outunit,'(a)')'dt,min_advective_margin_xi,min_advective_margin_eta,min_advective_margin_zeta,max_reported_CFL'
 write(outunit,'(*(es24.16,:,","))')DT0,cfl_min(2:4),cfl_global(1)
 close(outunit)
 endif
 call MPI_Finalize(ierr)
end program
