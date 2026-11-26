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
 real(8)::bb(7),xx(7),xxknown(7),diag(7),err,rel,linerr,cacheerr,before_norm,after_norm
 real(8)::entryerr,dplur_ratio,gmres_ratio,qchange,step_linear_residual
 integer::ii,jj,kk,ll,idx,stat,unit0,test0,analysis_save,solver_save,precon_save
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
   idx=idx+1;expected(idx)=known(idx)/dt0-rdt(ll,ii,jj,kk)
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
 if(MyID==0)close(unit0)
 contains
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
 end subroutine run_implicit_checks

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
