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

program native_implicit
 use native_fixture_eval
 use Krylov_SubSpace,only:gmres,norm_vec,LinearOperatorAX,FormRHS,GMRES_iteration, &
   last_linear_residual,validate_solver_options,InnerGmresTol
 use DPLUR,only:DPLUR_Solver
 use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update
 use Runge_Kutta_4,only:IncreamentRK4_unsteady
 use, intrinsic::ieee_arithmetic
 implicit none
 integer::i,j,k,l,ig,kg,idir,istep,high,reg,outunit
 real(8)::rad,phi,dr,dp,eta0,nn(3),dn(3),unitn(3),nlen,der(3),yy,zz,rrho,pp,vel(3),a
 real(8)::local(12),total(12),counts(12),ncounts(12),nr(12),er0(12),er1(12),e0(12)
 real(8)::ycoord,zcoord,profile,equivalence(2)
 real(8)::diag_test(7)
 real(8)::dense_test(3,3)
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
 call run_implicit_checks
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
   write(*,*)'NATIVE_IMPLICIT_CHECK_FAILED',code,MyID
   call MPI_Abort(MPI_COMM_WORLD,code,ier)
 endif
 end subroutine

 subroutine run_implicit_checks
 real(8),allocatable::known(:),bvec(:),xvec(:),ax(:),expected(:),zero(:)
 real(8),allocatable::qsave(:,:,:,:),jsave(:,:,:),rsave(:,:,:,:),hsave(:,:),vsave(:,:)
 real(8)::bb(7),xx(7),xxknown(7),err,rel,linerr,cacheerr,before_norm,after_norm
 real(8)::entryerr,dplur_ratio,gmres_ratio,qchange,step_linear_residual
 integer::ii,jj,kk,ll,idx,stat,test0,analysis_save,solver_save,precon_save
 allocate(known(Nsize),bvec(Nsize),xvec(Nsize),ax(Nsize),expected(Nsize),zero(Nsize))
 allocate(qsave,mold=ucons0);allocate(jsave,mold=jaco);allocate(rsave,mold=dUcons0)
 allocate(hsave,mold=shockh);allocate(vsave,mold=shockv)
 call require(Nsize==nx_local*nz_local*(5*(ny-1)+2),61)
 if(MyID==0)then
   open(newunit=unit0,file='implicit_contracts.csv',status='replace')
   write(unit0,'(a)')'check,value,tolerance'
 endif
 ! Independently known linear systems exercise scaling, zero RHS, exact
 ! Krylov closure, restarted convergence, and honest budget exhaustion.
 xxknown=[(.3d0+.07d0*ii,ii=1,7)]*(MyID+1)
 diag_test=3.7d0;bb=diag_test*xxknown
 call gmres(7,bb,xx,7,1.d-12,2,0,diagonal_action,stat)
 err=norm_vec(xx-xxknown)/norm_vec(xxknown)
 call require(stat==0.and.err<1.d-12,62)
 call record('scaled_identity_error',err,1.d-12)
 bb=0.d0
 call gmres(7,bb,xx,7,1.d-12,2,0,diagonal_action,stat)
 call require(stat==0.and.all(xx==0.d0),63)
 call record('zero_rhs_error',norm_vec(xx),0.d0)
 diag_test=[(1.d0+.2d0*ii+.01d0*MyID,ii=1,7)];bb=diag_test*xxknown
 call gmres(7,bb,xx,2,1.d-11,30,0,diagonal_action,stat)
 err=norm_vec(diag_test*xx-bb)/norm_vec(bb)
 call require(stat==0.and.err<1.d-11,64)
 call record('restarted_true_relative_residual',err,1.d-11)
 call gmres(7,bb,xx,1,1.d-14,1,0,diagonal_action,stat)
 call require(stat/=0.and.all(ieee_is_finite(xx)),65)
 call record('budget_failure_status',real(stat,8),1.d0)
 diag_test=0.d0
 call gmres(7,bb,xx,3,1.d-12,1,0,diagonal_action,stat)
 call require(stat/=0.and.all(ieee_is_finite(xx)),66)
 call record('singular_operator_failure_status',real(stat,8),1.d0)
 ! Runtime validation rejects unfinished or silently ignored routes.
 AnalysisType=1;Select_Kind_Solver=4;Select_Kind_Precon_Solver=0
 call validate_solver_options(stat);call require(stat==94,67)
 Select_Kind_Solver=3;Select_Kind_Precon_Solver=1
 call validate_solver_options(stat);call require(stat==96,68)
 Select_Kind_Precon_Solver=0
 call validate_solver_options(stat);call require(stat==0,69)
 call record('selector_contract',0.d0,0.d0)
 ! Project the base once and freeze it for the actual production action.
 ucons0=q;shockh=h;shockv=vsh
 call Calculate_Flux
 q=ucons0;h=shockh;vsh=shockv
 uconsOld=q;shockh_old=h;shockv_old=vsh
 qsave=ucons0;hsave=shockh;vsave=shockv;jsave=jaco;rsave=dUcons0
 qd=0.d0;hd=0.d0;vd=0.d0;idx=0
 do kk=1,nz_local
 do jj=1,ny-1
 do ii=1,nx_local
 do ll=1,5
   idx=idx+1
   known(idx)=.001d0*(ll+.1d0*wallsx(ii,kk)+.02d0*wallsy(ii,kk)+.03d0*wallsz(ii,kk))
   qd(ll,ii,jj,kk)=known(idx)
 enddo
 enddo
 enddo
 enddo
 do kk=1,nz_local
 do ii=1,nx_local
   idx=idx+1;known(idx)=.0002d0*(1.d0+wallsy(ii,kk)**2);hd(ii,kk)=known(idx)
   idx=idx+1;known(idx)=.0001d0*(1.d0+wallsx(ii,kk));vd(ii,kk)=known(idx)
 enddo
 enddo
 forced=0.d0
 call evaluate_d(q,qd,h,hd,vsh,vd,force,forced,rt,rdt,at,adt,qbt,qbd)
 dt0=.01d0;idx=0
 do kk=1,nz_local
 do jj=1,ny-1
 do ii=1,nx_local
 do ll=1,5
   idx=idx+1;expected(idx)=known(idx)/dt0
   if(jj>1.and..not.(ModelType==1.and.npx==0.and.ii==1).and. &
      .not.(Select_Scheme==1.and.npx==npx0-1.and.ii==nx_local)) &
      expected(idx)=expected(idx)-rdt(ll,ii,jj,kk)
 enddo
 enddo
 enddo
 enddo
 do kk=1,nz_local
 do ii=1,nx_local
   idx=idx+1;expected(idx)=known(idx)/dt0-vd(ii,kk)
   idx=idx+1;expected(idx)=known(idx)/dt0-adt(ii,kk)
 enddo
 enddo
 call LinearOperatorAX(Nsize,known,ax)
 err=norm_vec(ax-expected)/max(1.d0,norm_vec(expected))
 call require(err<1.d-12,70)
 call record('production_action_AD_relative_error',err,1.d-12)
 call dump_vector('action.bin',ax)
 call require(all(ucons0==qsave).and.all(shockh==hsave).and.all(shockv==vsave) &
   .and.all(jaco==jsave).and.all(dUcons0==rsave),71)
 call record('matvec_state_cache_mutation',0.d0,0.d0)
 zero=0.d0;call LinearOperatorAX(Nsize,zero,ax)
 call require(all(ax==0.d0),72)
 call record('production_action_zero',norm_vec(ax),0.d0)
 ! Manufactured known solution under the genuine coupled AD operator.
 dt0=1.d-7
 call LinearOperatorAX(Nsize,known,bvec)
 call gmres(Nsize,bvec,xvec,10,1.d-10,3,0,status=stat)
 call LinearOperatorAX(Nsize,xvec,ax)
 rel=norm_vec(ax-bvec)/norm_vec(bvec);linerr=norm_vec(xvec-known)/norm_vec(known)
 call require(stat==0.and.rel<1.d-10.and.linerr<1.d-9,73)
 call record('coupled_true_linear_residual',rel,1.d-10)
 call record('coupled_known_solution_error',linerr,1.d-9)
 call dump_vector('linear_solution.bin',xvec)
 ! Actual pseudo-time entries: bounded admissibility/cache smoke only.
 call FormRHS(Nsize,bvec);before_norm=norm_vec(bvec)
 call GMRES_iteration(stat);step_linear_residual=last_linear_residual
 call require(stat==0.and.step_linear_residual<=InnerGmresTol,74)
 call FormRHS(Nsize,bvec);after_norm=norm_vec(bvec);gmres_ratio=after_norm/before_norm
 call check_state(75)
 jsave=jaco;call Calculate_Jaco
 cacheerr=maxval(abs(jaco-jsave));call require(cacheerr==0.d0,76)
 call record('GMRES_step_true_linear_residual',step_linear_residual,InnerGmresTol)
 call record('GMRES_step_nonlinear_rhs_ratio',gmres_ratio,-1.d0)
 call record('GMRES_step_geometry_cache_error',cacheerr,0.d0)
 ! DPLUR retains approximate matrices; check that accepted physical caches
 ! use conservative metrics, not its analytic coefficient-building geometry.
 ucons0=q;shockh=h;shockv=vsh;call Calculate_Flux
 call UtoCV_CPG(Rho_inf,U_inf,V_inf,W_inf,P_inf,CV_INF(1:5))
 call UtoFlux_CPG3D(Rho_inf,U_inf,V_inf,W_inf,P_inf,FINV_INF(1:5),GINV_INF(1:5),HINV_INF(1:5))
 CFL_Start=1.d-5;CFL_End=CFL_Start;StepChangeCFLStart=2;StepChangeCFL=1
 call Calculate_TimeSteps(1)
 call record('DPLUR_step_dt',dt0,-1.d0)
 call FormRHS(Nsize,bvec);before_norm=norm_vec(bvec)
 call DPLUR_Solver
 call check_state(77)
 call FormRHS(Nsize,bvec);after_norm=norm_vec(bvec);dplur_ratio=after_norm/before_norm
 jsave=jaco;call Calculate_Jaco
 cacheerr=maxval(abs(jaco-jsave));call require(cacheerr==0.d0,78)
 call record('DPLUR_step_geometry_cache_error',cacheerr,0.d0)
 call record('DPLUR_step_nonlinear_rhs_ratio',dplur_ratio,-1.d0)
 call selected_system_contracts
 if(MyID==0)close(unit0)
 end subroutine run_implicit_checks
 subroutine dense_action(n0,x0,y0)
 integer,intent(in)::n0
 real(8),intent(in)::x0(n0)
 real(8),intent(out)::y0(n0)
 y0=matmul(dense_test,x0)
 end subroutine

 subroutine reference_pack(rr,aa,vv,out)
 real(8),intent(in)::rr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::out(Nsize)
 integer::ii,jj,kk,ll,idx
 logical::algebraic
 idx=0
 do kk=1,nz_local
 do jj=1,ny-1
 do ii=1,nx_local
  algebraic=jj==1
  if(ModelType==1.and.npx==0.and.ii==1)algebraic=.true.
  if(Select_Scheme==1.and.npx==npx0-1.and.ii==nx_local)algebraic=.true.
  do ll=1,5
   idx=idx+1;out(idx)=rr(ll,ii,jj,kk)
   if(algebraic)out(idx)=0.d0
  enddo
 enddo
 enddo
 enddo
 do kk=1,nz_local
 do ii=1,nx_local
  idx=idx+1;out(idx)=vv(ii,kk)
  idx=idx+1;out(idx)=aa(ii,kk)
 enddo
 enddo
 end subroutine

 subroutine selected_system_contracts
 real(8)::b3(3),s3(3),x3(3),value,eps,errors(3)
 real(8),allocatable::direction(:),action(:),base(:),shifted(:),derivative(:)
 integer::ii,jj,kk,ll,idx,ist,trial
 dense_test=reshape([4.d0,2.d0,0.d0,1.d0,6.d0,-3.d0,-1.d0,1.d0,5.d0],[3,3])
 dense_test(1,1)=dense_test(1,1)+.1d0*MyID
 x3=[1.d0,-2.d0,3.d0]*(MyID+1);b3=matmul(dense_test,x3)
 call gmres(3,b3,s3,12,1.d-12,2,0,dense_action,ist)
 value=norm_vec(s3-x3)/norm_vec(x3)
 call require(ist==0.and.value<1.d-12,81)
 call record('dense_nonnormal_solution_error',value,1.d-12)
 allocate(direction(Nsize),action(Nsize),base(Nsize),shifted(Nsize),derivative(Nsize))
 ucons0=q;shockh=h;shockv=vsh;call Calculate_Flux
 uconsOld=ucons0;shockh_old=shockh;shockv_old=shockv;dt0=.01d0
 call evaluate(q,h,vsh,force,r0,a0,qb0)
 call reference_pack(r0,a0,vsh,base)
 call FormRHS(Nsize,shifted)
 value=norm_vec(shifted-base)/max(1.d0,norm_vec(base))
 call require(value<1.d-12,82)
 call record('selected_rhs_reference_error',value,1.d-12)
 idx=0;qd=0.d0;hd=0.d0;vd=0.d0
 do kk=1,nz_local
 do jj=1,ny-1
 do ii=1,nx_local
 do ll=1,5
  idx=idx+1;direction(idx)=.001d0*(ll+.1d0*wallsx(ii,kk)+.02d0*wallsy(ii,kk)+.03d0*wallsz(ii,kk))
  qd(ll,ii,jj,kk)=direction(idx)
 enddo
 enddo
 enddo
 enddo
 do kk=1,nz_local
 do ii=1,nx_local
  idx=idx+1;direction(idx)=.0002d0*(1.d0+wallsy(ii,kk)**2);hd(ii,kk)=direction(idx)
  idx=idx+1;direction(idx)=.0001d0*(1.d0+wallsx(ii,kk));vd(ii,kk)=direction(idx)
 enddo
 enddo
 call LinearOperatorAX(Nsize,direction,action)
 derivative=direction/dt0-action
 do trial=1,3
  eps=.1d0/2.d0**(trial-1)
  call evaluate(q+eps*qd,h+eps*hd,vsh+eps*vd,force,rt,at,qbt)
  call reference_pack(rt,at,vsh+eps*vd,shifted)
  errors(trial)=norm_vec(shifted-base-eps*derivative)/max(1.d0,norm_vec(base))
 enddo
 call record('implicit_primal_taylor_error_eps1',errors(1),-1.d0)
 call record('implicit_primal_taylor_error_eps2',errors(2),-1.d0)
 call record('implicit_primal_taylor_error_eps3',errors(3),-1.d0)
 call require(errors(1)>0.d0.and.errors(2)>0.d0,83)
 call require(errors(2)/errors(1)<.35d0.and.errors(3)/errors(2)<.35d0,84)
 call record('implicit_primal_taylor_ratio_21',errors(2)/errors(1),.35d0)
 call record('implicit_primal_taylor_ratio_32',errors(3)/errors(2),.35d0)
 end subroutine
 subroutine diagonal_action(n0,x0,y0)
 integer,intent(in)::n0
 real(8),intent(in)::x0(n0)
 real(8),intent(out)::y0(n0)
 y0=diag_test*x0
 end subroutine
 subroutine record(name,value,tolerance)
 character(*),intent(in)::name
 real(8),intent(in)::value,tolerance
 if(MyID==0)write(unit0,'(a,2(",",es24.16))')name,value,tolerance
 end subroutine
 subroutine check_state(code)
 integer,intent(in)::code
 call require(all(ieee_is_finite(ucons0)).and.all(ieee_is_finite(shockh)) &
   .and.all(ieee_is_finite(shockv)).and.all(ieee_is_finite(dUcons0)),code)
 call require(minval(rho(1:nx_local,:,1:nz_local))>0.d0.and.minval(p(1:nx_local,:,1:nz_local))>0.d0 &
   .and.minval(shockh(1:nx_local,1:nz_local))>0.d0,code)
 end subroutine

 subroutine dump_vector(filename,vec)
 character(*),intent(in)::filename
 real(8),intent(in)::vec(Nsize)
 real(8),allocatable::localq(:,:,:,:),globalq(:,:,:,:),localh(:,:),globalh(:,:),localv(:,:),globalv(:,:)
 integer::ii,jj,kk,ll,idx,ix,kz,unit0,ier
 allocate(localq(5,nx,ny-1,nz),globalq(5,nx,ny-1,nz),localh(nx,nz),globalh(nx,nz), &
   localv(nx,nz),globalv(nx,nz))
 localq=0.d0;localh=0.d0;localv=0.d0;idx=0
 do kk=1,nz_local
 kz=K_offset(npz)+kk-1
 do jj=1,ny-1
 do ii=1,nx_local
 ix=I_offset(npx)+ii-1
 do ll=1,5
   idx=idx+1;localq(ll,ix,jj,kz)=vec(idx)
 enddo
 enddo
 enddo
 enddo
 do kk=1,nz_local
 kz=K_offset(npz)+kk-1
 do ii=1,nx_local
 ix=I_offset(npx)+ii-1
   idx=idx+1;localh(ix,kz)=vec(idx)
   idx=idx+1;localv(ix,kz)=vec(idx)
 enddo
 enddo
 call MPI_Reduce(localq,globalq,size(localq),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ier)
 call MPI_Reduce(localh,globalh,size(localh),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ier)
 call MPI_Reduce(localv,globalv,size(localv),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ier)
 if(MyID==0)then
   open(newunit=unit0,file=filename,form='unformatted',access='stream',status='replace')
   write(unit0)nx,ny-1,nz,globalq,globalh,globalv
   close(unit0)
 endif
 end subroutine
end program native_implicit
