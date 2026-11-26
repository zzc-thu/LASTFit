from pathlib import Path
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_implicit_repair'
p=P/'src/Module_LNS.f90';s=p.read_text(encoding='utf-8')
s=s.replace('use SF_CFD_Global,only:npx0,npz0','use SF_CFD_Global,only:npx0,npz0,Nz\n+ use MPI,only:MPI_INTEGER,MPI_MAX'.replace('\n+','\n'))
s=s.replace('nz_local*npz0','Nz')
s=s.replace(' call Calculate_freestream(step)\n call LNS_BC_update',' call sf_halo_surface(LNS_ShockHp0,nx_local,nz_local,overlap,1)\n call sf_halo_surface(LNS_ShockVp0,nx_local,nz_local,overlap,1)\n call Calculate_freestream(step)\n call LNS_BC_update')
p.write_text(s,encoding='utf-8',newline='\r\n')
s=(P/'tests/native_implicit.f90').read_text(encoding='utf-8')
s=s[:s.index(' call run_implicit_checks')]
s=s.replace('program native_implicit','program native_temporal')
s=s.replace(' use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update',' use SF_LNS,only:LNS_Solver_RHS,LNS_BC_update,Calculate_freestream,lns_rk4_vector, &\n   lns_startup_step,lns_ab_weights,lns_checkpoint_contract')
s+=''' call run_time_checks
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
 x_grid_steady=x_grid;shockxtau_steady=.02d0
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
   call CVtoU_CPG(Ucons0_steady(:,ii,jj,kk),Rho0(ii,jj,kk),U0(ii,jj,kk),V0(ii,jj,kk), &
     W0(ii,jj,kk),P0(ii,jj,kk))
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
'''
(P/'tests/native_temporal.f90').write_text(s,encoding='utf-8',newline='\r\n')
# Derive bounded launcher from the established native suite; preserve failure directories.
s=(P/'tools/run_implicit_suite.ps1').read_text(encoding='utf-8')
s=s.replace('acceptance_01','acceptance_time_01').replace('results/implicit_native/','results/temporal_native/').replace('implicit_test.exe','temporal_test.exe')
a=s.index('$cases=@(');b=s.index('if($OnlyCases.Count)',a)
s=s[:a]+'''$cases=@(
 @{name='model1_low_np1';model=1;high=0;np=1;scheme=5;twall=2},
 @{name='model4_low_np1';model=4;high=0;np=1;scheme=5;twall=2},
 @{name='model1_low_np4';model=1;high=0;np=4;scheme=5;twall=2},
 @{name='model4_low_np4';model=4;high=0;np=4;scheme=5;twall=2}
)
'''+s[b:]
s=s.replace('$info=New-Object Diagnostics.ProcessStartInfo',"New-Item -ItemType Directory -Path (Join-Path $dir 'LNSResults') | Out-Null\n $info=New-Object Diagnostics.ProcessStartInfo")
s=s.replace('Native implicit algebra/adapters and one-step admissibility/cache checks; not production convergence','RK4/AB4 temporal contracts, analytic harmonic sampler, curved-grid startup smoke and restart guards; not physical response convergence')
(P/'tools/run_temporal_suite.ps1').write_text(s,encoding='utf-8-sig')
# Incremental module rebuild and correct complete solver relink.
s=(P/'tools/build_implicit.ps1').read_text(encoding='utf-8').replace("'Module_CFD.f90','Shared_Production.f90','Module_DPLUR.f90','Module_Krylov.f90','main.f90'","'Module_CFD.f90','Shared_Production.f90','Module_DPLUR.f90','Module_Krylov.f90','Module_LNS.f90','main.f90'")
(P/'tools/build_implicit.ps1').write_text(s,encoding='utf-8-sig')
print('Temporal native driver and bounded four-case launcher prepared')
