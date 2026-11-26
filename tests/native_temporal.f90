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

program native_temporal
 use native_fixture_eval
 use Krylov_SubSpace,only:gmres,norm_vec,LinearOperatorAX,FormRHS,GMRES_iteration, &
   last_linear_residual,validate_solver_options,InnerGmresTol
 use DPLUR,only:DPLUR_Solver
 use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update,Calculate_freestream,lns_rk4_vector, &
   lns_startup_step,lns_ab_weights,lns_checkpoint_contract
 use Runge_Kutta_4,only:IncreamentRK4_unsteady
 use, intrinsic::ieee_arithmetic
 implicit none
 integer::i,j,k,l,ig,kg,idir,istep,high,reg,outunit
 real(8)::rad,phi,dr,dp,eta0,nn(3),dn(3),unitn(3),nlen,der(3),yy,zz,rrho,pp,vel(3),a
 real(8)::local(12),total(12),counts(12),ncounts(12),nr(12),er0(12),er1(12),e0(12)
 real(8)::ycoord,zcoord,profile,equivalence(2)
 real(8)::diag_test(7)
 integer::unit0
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
 nx=12;ny=9;nz=8
 if(ModelType == 1) nx=13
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
 call run_time_checks
 call MPI_Finalize(ierr)
 contains
 subroutine require(ok,code)
 logical,intent(in)::ok
 integer,intent(in)::code
 integer::bad,global_bad,ier
 bad=0
 if(.not.ok)bad=1
 call MPI_Allreduce(bad,global_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ier)
 if(global_bad/=0)then
   write(*,*)'NATIVE_TEMPORAL_CHECK_FAILED',code,MyID
   call MPI_Abort(MPI_COMM_WORLD,code,ier)
 endif
 end subroutine
 subroutine record(name,value)
 character(*),intent(in)::name
 real(8),intent(in)::value
 real(8)::g
 call MPI_Allreduce(value,g,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(MyID==0)write(unit0,'(a,",",es24.16)')name,g
 end subroutine
 subroutine oscillator(n,t,y,f)
 integer,intent(in)::n
 real(8),intent(in)::t,y(n)
 real(8),intent(out)::f(n)
 call Calculate_freestream(0,time_value=t)
 f(1)=y(2)
 f(2)=-y(1)+(rho_free(1,ny,1)-rho_inf)/(epsilon*mach_ref)
 end subroutine
 subroutine run_time_checks
 real(8)::w(4),cc,ss,phase,expected(8),got(8),amplitudes(4),err,ts,ct,hh(2,4),yy0(2),ff(2)
 real(8)::errors(4),order0,dt,tt,omega,phi0,exact(2),saved_dt,xyzerr,vals(3),sums(3)
 real(8),allocatable::xsave(:,:,:)
 integer::mode,ii,jj,kk,ll,case0,step,nsteps,istat,next0
 if(MyID==0)then
   open(newunit=unit0,file='temporal_contracts.csv',status='replace')
   write(unit0,'(a)')'check,value'
 endif
 LNS_dt=.002d0;k_infty=1.7d0;epsilon=1.d-5
 x_grid_steady=1.1d0;shockxtau_steady=.02d0
 ! Deterministic coordinates exercise integer, half-stage and AB history forcing.
 do mode=1,4
   Pert_Type=mode;C_inf=1.d0
   if(mode==1)C_inf=1.d0+1.d0/mach_ref
   if(mode==2)C_inf=1.d0-1.d0/mach_ref
   do case0=1,3
     if(case0==1)call Calculate_freestream(7)
     if(case0==2)call Calculate_freestream(0,time_value=6.5d0*LNS_dt)
     if(case0==3)call Calculate_freestream(7,ab_order=4)
     w=0.d0;w(1)=1.d0
     if(case0==3)call lns_ab_weights(4,w)
     err=0.d0
     do kk=1,nz_local
     do ii=1,nx_local
       cc=0.d0;ss=0.d0
       do ll=1,4
         ts=LNS_dt*(8-ll)
         if(case0==2)ts=6.5d0*LNS_dt
         phase=k_infty*(x_grid_steady(ii,ny,kk)-1.d0-C_inf*ts)
         cc=cc+w(ll)*cos(phase)
         ss=ss-w(ll)*k_infty*(shockxtau_steady(ii,kk)-C_inf)*sin(phase)
       enddo
       amplitudes=[epsilon*mach_ref,0.d0,0.d0,0.d0]
       if(mode==1)amplitudes(2)=epsilon
       if(mode==2)amplitudes(2)=-epsilon
       if(mode<=2)amplitudes(4)=epsilon/mach_ref
       if(mode==4)amplitudes(3)=epsilon
       expected(1:4)=cc*amplitudes;expected(5:8)=ss*amplitudes
       got=[rho_free(ii,ny,kk)-rho_inf,u_free(ii,ny,kk)-u_inf,v_free(ii,ny,kk)-v_inf, &
           p_free(ii,ny,kk)-p_inf,rho_pert_tau(ii,ny,kk),u_pert_tau(ii,ny,kk), &
           v_pert_tau(ii,ny,kk),p_pert_tau(ii,ny,kk)]
       err=max(err,maxval(abs(got-expected)))
     enddo
     enddo
     call require(err<5.d-15,101)
     call record('forcing_mode_error',err)
   enddo
 enddo
 ! Fourth-order integration check using the actual sampler and startup helper.
 allocate(xsave,mold=x_grid_steady);xsave=x_grid_steady
 phi0=.3d0;C_inf=.7d0;k_infty=1.7d0;omega=k_infty*C_inf;Pert_Type=1
 x_grid_steady=1.d0+phi0/k_infty;shockxtau_steady=0.d0
 epsilon=.01d0
 do case0=1,4
   dt=.04d0/2.d0**(case0-1);LNS_dt=dt;nsteps=nint(.8d0/dt)
   yy0=[cos(phi0),omega*sin(phi0)]/(1.d0-omega**2);hh(:,4)=yy0
   do step=1,3
     call lns_rk4_vector(2,yy0,(step-1)*dt,dt,oscillator)
     hh(:,4-step)=yy0
   enddo
   call lns_ab_weights(4,w)
   do step=4,nsteps
     call Calculate_freestream(step-1,ab_order=4)
     ff(1)=sum(w*hh(2,:))
     ff(2)=-sum(w*hh(1,:))+(rho_free(1,ny,1)-rho_inf)/(epsilon*mach_ref)
     yy0=hh(:,1)+dt*ff
     hh(:,4)=hh(:,3);hh(:,3)=hh(:,2);hh(:,2)=hh(:,1);hh(:,1)=yy0
   enddo
   exact=[cos(phi0-omega*.8d0),omega*sin(phi0-omega*.8d0)]/(1.d0-omega**2)
   errors(case0)=maxval(abs(yy0-exact))
   call record('oscillator_error',errors(case0))
   if(case0>1)then
     order0=log(errors(case0-1)/errors(case0))/log(2.d0)
     call record('oscillator_order',order0)
     call require(order0>3.6d0.and.order0<4.5d0,102)
   endif
 enddo
 x_grid_steady=xsave
 ! Initialize a genuine projected curved-grid base (not a steady solution).
 ucons0=q;shockh=h;shockv=vsh
 call Calculate_Flux
 Ucons0_steady=ucons0;shockH_steady=shockh;shockV_steady=shockv
 shockNormalx_steady=shockNormalx;shockNormaly_steady=shockNormaly;shockNormalz_steady=shockNormalz
 shockXtau_steady=shockXtau
 do kk=1-overlap,nz_local+overlap
 do jj=1,ny
 do ii=1-overlap,nx_local+overlap
   call CVtoU_CPG(Rho0(ii,jj,kk),U0(ii,jj,kk),V0(ii,jj,kk), &
     W0(ii,jj,kk),P0(ii,jj,kk),Ucons0_steady(:,ii,jj,kk))
   T0(ii,jj,kk)=gamma*mach_ref**2*P0(ii,jj,kk)/Rho0(ii,jj,kk)
   x_grid_steady(ii,jj,kk)=WallSx(ii,kk)+WallNormalX(ii,kk)*shockH_steady(ii,kk)*Heta(ii,jj,kk)
 enddo
 enddo
 enddo
 Pert_Type=1;C_inf=1.d0+1.d0/mach_ref;LNS_dt=1.d-7;epsilon=0.d0
 LNS_CVp0=0.d0;LNS_ShockHp0=0.d0;LNS_ShockVp0=0.d0
 call lns_startup_step(1)
 err=max(maxval(abs(LNS_CVp0)),maxval(abs(LNS_ShockHp0)),maxval(abs(LNS_ShockVp0)))
 call record('zero_startup_error',err);call require(err==0.d0,103)
 epsilon=1.d-6
 call lns_startup_step(1)
 call require(all(ieee_is_finite(LNS_CVp0)).and.all(ieee_is_finite(LNS_ShockHp0)),104)
 xyzerr=0.d0
 do kk=1,nz_local
 do jj=1,ny
 do ii=1,nx_local
   xyzerr=max(xyzerr,abs(y_grid(ii,jj,kk)-WallSy(ii,kk)-WallNormalY(ii,kk)*shockH(ii,kk)*Heta(ii,jj,kk)))
   xyzerr=max(xyzerr,abs(z_grid(ii,jj,kk)-WallSz(ii,kk)-WallNormalZ(ii,kk)*shockH(ii,kk)*Heta(ii,jj,kk)))
 enddo
 enddo
 enddo
 call require(xyzerr<1.d-14,105);call record('XYZ_update_error',xyzerr)
 vals=[sum(abs(LNS_CVp0(:,1:nx_local,1:ny-1,1:nz_local))), &
       sum(abs(LNS_ShockHp0(1:nx_local,1:nz_local))),sum(abs(LNS_ShockVp0(1:nx_local,1:nz_local)))]
 call MPI_Allreduce(vals,sums,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call require(sums(1)>0.d0.and.sums(3)>0.d0,106)
 call record('forced_startup_q_sum',sums(1));call record('forced_startup_h_sum',sums(2));call record('forced_startup_v_sum',sums(3))
 ! Checkpoint contract: new marker accepted; altered dt and absent legacy marker rejected.
 next0=8;call lns_checkpoint_contract(.true.,next0,istat);call require(istat==0,107)
 next0=0;call lns_checkpoint_contract(.false.,next0,istat);call require(istat==0.and.next0==8,108)
 saved_dt=LNS_dt;LNS_dt=2.d0*saved_dt
 call lns_checkpoint_contract(.false.,next0,istat);call require(istat/=0,109)
 LNS_dt=saved_dt
 if(MyID==0)then
   open(newunit=ii,file='LNSResults/integration_contract_v2.dat',status='old');close(ii,status='delete')
 endif
 call MPI_Barrier(MPI_COMM_WORLD,ierr)
 call lns_checkpoint_contract(.false.,next0,istat);call require(istat/=0,110)
 call record('checkpoint_guard_controls_pass',1.d0)
 if(MyID==0)close(unit0)
 end subroutine
end program native_temporal
