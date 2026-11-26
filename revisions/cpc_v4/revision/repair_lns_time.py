from pathlib import Path
import shutil,hashlib,json,re
R=Path(__file__).resolve().parents[1]; P=R/'code/LASTFit_implicit_repair'; f=P/'src/Module_LNS.f90'
B=R/'revision/history/pre_time_fix_source'
assert not B.exists(),'One-shot repair already backed up; do not overwrite maintained source'
B.mkdir(parents=True)
for d in ['src','tests','tools']:shutil.copytree(P/d,B/d)
shutil.copy2(R/'code/LASTFit_dd59_implicit_repair_source.zip',B/'LASTFit_dd59_implicit_repair_source.zip')
s=f.read_text(encoding='utf-8')
for name in ['LNS_Solver_RHS','LNS_BC_update']:
    body=re.search(r'(?im)^  subroutine '+name+r'\b.*?^  end subroutine '+name,s,re.S|re.M).group()
    (B/(name+'.txt')).write_text(body,encoding='utf-8')
s=s.replace('  contains','''  abstract interface
    subroutine lns_vector_rhs(n,t,y,f)
      import rk
      integer,intent(in)::n
      real(rk),intent(in)::t,y(n)
      real(rk),intent(out)::f(n)
    end subroutine
  end interface
  contains''',1)
start=s.index('    IF(IF_Continue_LNS == 1)then')
end=s.index('     DO LNS_Steps = LNS_start',start)
s=s[:start]+'''    if(IF_Continue_LNS == 1)then
      call lns_checkpoint_contract(.false.,LNS_start)
      call READ_LNS_RESULTS
    else
      call Calculate_freestream(0)
      call LNS_BC_update(LNS_ShockHp0,LNS_ShockVp0,0)
      call lns_sync_physical_state
      LNS_CVp4=LNS_CVp0; LNS_ShockHp4=LNS_ShockHp0; LNS_ShockVp4=LNS_ShockVp0
      ! Three classical RK4 steps provide fourth-order starting histories.
      do LNS_Steps=1,min(3,LNS_Steps_Max)
        call lns_startup_step(LNS_Steps)
        select case(LNS_Steps)
        case(1)
          LNS_CVp3=LNS_CVp0; LNS_ShockHp3=LNS_ShockHp0; LNS_ShockVp3=LNS_ShockVp0
        case(2)
          LNS_CVp2=LNS_CVp0; LNS_ShockHp2=LNS_ShockHp0; LNS_ShockVp2=LNS_ShockVp0
        case(3)
          LNS_CVp1=LNS_CVp0; LNS_ShockHp1=LNS_ShockHp0; LNS_ShockVp1=LNS_ShockVp0
        end select
      enddo
      LNS_start=4
    endif

'''+s[end:]
s=s.replace('call Calculate_freestream(LNS_Steps)','call Calculate_freestream(LNS_Steps-1,ab_order=4)',1)
s=s.replace('LNS_ShockHp1 + LNS_ShockVp1  * LNS_dt','LNS_ShockHp1 + AB_Sum_SVp0 * LNS_dt',1)
start=s.index('       call LNS_BC_Update('); end=s.index('       ! Update the fields',start)
s=s[:start]+'''       ! The BC projection belongs to the new time, not the AB-weighted force.
       call Calculate_freestream(LNS_Steps)
       call LNS_BC_Update(LNS_ShockHp0,LNS_ShockVp0,LNS_Steps)
       call lns_sync_physical_state
'''+s[end:]
# The old writer left the iteration-number record commented out.
mark='     if(MyId == 0 ) write(*,*)"Saving flow field finished"'
s=s.replace(mark,'     loc_jc=Iter+1\n     call lns_checkpoint_contract(.true.,loc_jc)\n'+mark,1)
start=s.index('SUBROUTINE Calculate_freestream(Iter)');end=s.index('END SUBROUTINE Calculate_freestream',start)+len('END SUBROUTINE Calculate_freestream')
s=s[:start]+'''subroutine lns_ab_weights(order,w)
 integer,intent(in)::order
 real(rk),intent(out)::w(4)
 w=0.d0
 select case(order)
 case(1); w(1)=1.d0
 case(2); w(1:2)=[1.5d0,-.5d0]
 case(3); w(1:3)=[23.d0,-16.d0,5.d0]/12.d0
 case(4); w=[55.d0,-59.d0,37.d0,-9.d0]/24.d0
 case default
   call MPI_Abort(MPI_COMM_WORLD,97,ierr)
 end select
end subroutine

subroutine Calculate_freestream(Iter,time_value,ab_order)
 integer(ik),intent(in)::Iter
 real(rk),optional,intent(in)::time_value
 integer,optional,intent(in)::ab_order
 integer::i,j,k,l,order
 real(rk)::weights(4),phase,c,ct,t,ar,au,av,ap
 order=1
 if(present(ab_order))order=ab_order
 call lns_ab_weights(order,weights)
 ar=epsilon*mach_ref; au=0.d0; av=0.d0; ap=0.d0
 select case(Pert_Type)
 case(1); au=epsilon; ap=epsilon*mach_ref*gamma/(gamma*mach_ref*mach_ref)
 case(2); au=-epsilon; ap=epsilon*mach_ref*gamma/(gamma*mach_ref*mach_ref)
 case(3)
 case default; av=epsilon
 end select
 rho_free=rho_inf; u_free=u_inf; v_free=v_inf; w_free=w_inf; p_free=p_inf
 t_free=gamma*mach_ref**2*p_inf/rho_inf
 rho_pert_tau=0.d0; u_pert_tau=0.d0; v_pert_tau=0.d0; w_pert_tau=0.d0; p_pert_tau=0.d0
 j=ny
 do k=1-overlap,nz_local+overlap
 do i=1-overlap,nx_local+overlap
   c=0.d0;ct=0.d0
   do l=1,order
     ! Integer stages preserve the prescribed original phase expression.
     t=C_inf*LNS_dt*(Iter-l+1)
     if(present(time_value))t=C_inf*(time_value-LNS_dt*(l-1))
     phase=k_infty*((x_grid_steady(i,j,k)-1.d0)-t)
     c=c+weights(l)*cos(phase)
     ct=ct-weights(l)*k_infty*(shockxtau_steady(i,k)-C_inf)*sin(phase)
   enddo
   rho_free(i,j,k)=rho_inf+ar*c; u_free(i,j,k)=u_inf+au*c
   v_free(i,j,k)=v_inf+av*c; p_free(i,j,k)=p_inf+ap*c
   t_free(i,j,k)=gamma*mach_ref**2*p_free(i,j,k)/rho_free(i,j,k)
   rho_pert_tau(i,j,k)=ar*ct; u_pert_tau(i,j,k)=au*ct
   v_pert_tau(i,j,k)=av*ct; p_pert_tau(i,j,k)=ap*ct
 enddo
 enddo
 ! All primitive variables here are Cartesian scalars under the polar map.
 call sf_halo_scalar(rho_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(u_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(v_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(w_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(p_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(t_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(rho_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(u_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(v_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(w_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(p_pert_tau,nx_local,ny,nz_local,overlap,1)
end subroutine Calculate_freestream

subroutine lns_rk4_vector(n,y,t,dt,rhs)
 integer,intent(in)::n
 real(rk),intent(inout)::y(n)
 real(rk),intent(in)::t,dt
 procedure(lns_vector_rhs)::rhs
 real(rk)::a(n),b(n),c(n),d(n)
 call rhs(n,t,y,a)
 call rhs(n,t+dt/2.d0,y+dt*a/2.d0,b)
 call rhs(n,t+dt/2.d0,y+dt*b/2.d0,c)
 call rhs(n,t+dt,y+dt*c,d)
 y=y+dt*(a+2.d0*b+2.d0*c+d)/6.d0
end subroutine

subroutine lns_stage_vector_rhs(n,t,y,f)
 integer,intent(in)::n
 real(rk),intent(in)::t,y(n)
 real(rk),intent(out)::f(n)
 real(rk)::q(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
 real(rk)::h(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),v(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 integer::i,j,k,l,m
 q=0.d0;h=0.d0;v=0.d0;m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;q(l,i,j,k)=y(m)
   enddo
   enddo
   m=m+1;h(i,k)=y(m);m=m+1;v(i,k)=y(m)
 enddo
 enddo
 call Calculate_freestream(0,time_value=t)
 call LNS_Solver_RHS(q,h,v,Rd,ShockAcd,shockAc,0,shocknormalxd,shocknormalyd,shocknormalzd,shockXtaud)
 m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;f(m)=Rd(l,i,j,k)
   enddo
   enddo
   m=m+1;f(m)=v(i,k);m=m+1;f(m)=ShockAcd(i,k)
 enddo
 enddo
end subroutine

subroutine lns_startup_step(step)
 integer,intent(in)::step
 integer::n,m,i,j,k,l
 real(rk),allocatable::y(:)
 n=nx_local*nz_local*(NumVar*(Ny-1)+2);allocate(y(n));m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;y(m)=LNS_CVp0(l,i,j,k)
   enddo
   enddo
   m=m+1;y(m)=LNS_ShockHp0(i,k);m=m+1;y(m)=LNS_ShockVp0(i,k)
 enddo
 enddo
 call lns_rk4_vector(n,y,(step-1)*LNS_dt,LNS_dt,lns_stage_vector_rhs)
 m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;LNS_CVp0(l,i,j,k)=y(m)
   enddo
   enddo
   m=m+1;LNS_ShockHp0(i,k)=y(m);m=m+1;LNS_ShockVp0(i,k)=y(m)
 enddo
 enddo
 call Calculate_freestream(step)
 call LNS_BC_update(LNS_ShockHp0,LNS_ShockVp0,step)
 call lns_sync_physical_state
end subroutine

subroutine lns_sync_physical_state
 integer::i,j,k
 Ucons0=Ucons0_steady+LNS_CVp0
 shockH=shockH_steady+LNS_ShockHp0;shockV=shockV_steady+LNS_ShockVp0
 shockNormalx=shockNormalx_steady+shocknormalxd;shockNormaly=shockNormaly_steady+shocknormalyd
 shockNormalz=shockNormalz_steady+shocknormalzd;shockXtau=shockXtau_steady+shockXtaud
 do k=1-overlap,nz_local+overlap
 do j=1,Ny
 do i=1-overlap,nx_local+overlap
   X_grid(i,j,k)=WallSx(i,k)+WallNormalX(i,k)*shockH(i,k)*Heta(i,j,k)
   Y_grid(i,j,k)=WallSy(i,k)+WallNormalY(i,k)*shockH(i,k)*Heta(i,j,k)
   Z_grid(i,j,k)=WallSz(i,k)+WallNormalZ(i,k)*shockH(i,k)*Heta(i,j,k)
 enddo
 enddo
 enddo
end subroutine

subroutine lns_checkpoint_contract(writing,next_step,status)
 use SF_CFD_Global,only:npx0,npz0
 logical,intent(in)::writing
 integer,intent(inout)::next_step
 integer,optional,intent(out)::status
 integer::u,ios,version,dims(6),step0,global_ios,ier
 real(rk)::params(6),expected(6)
 expected=[LNS_dt,k_infty,epsilon,C_inf,Gamma,Mach_Ref];ios=0
 if(writing)then
   call MPI_Barrier(MPI_COMM_WORLD,ier)
   if(MyID==0)then
     open(newunit=u,file='LNSResults/IterationNumber.dat',form='unformatted',status='replace',iostat=ios)
     if(ios==0)then
       write(u,iostat=ios)next_step
       close(u)
     endif
     if(ios==0)then
       open(newunit=u,file='LNSResults/integration_contract_v2.dat',status='replace',iostat=ios)
       if(ios==0)then
         write(u,*,iostat=ios)2,Nx,Ny,nz_local*npz0,npx0,npz0,Pert_Type,next_step,expected
         close(u)
       endif
     endif
   endif
 else
   open(newunit=u,file='LNSResults/integration_contract_v2.dat',status='old',iostat=ios)
   if(ios==0)then
     read(u,*,iostat=ios)version,dims,step0,params
     close(u)
     if(ios==0)then
       if(version/=2.or.any(dims/=[Nx,Ny,nz_local*npz0,npx0,npz0,Pert_Type]).or.step0<4)ios=98
       if(any(abs(params-expected)>1.d-13*max(1.d0,abs(expected))))ios=98
       next_step=step0
     endif
   endif
   if(ios==0)then
     open(newunit=u,file='LNSResults/IterationNumber.dat',form='unformatted',status='old',iostat=ios)
     if(ios==0)then
       read(u,iostat=ios)step0
       close(u)
       if(ios==0.and.step0/=next_step)ios=98
     endif
   endif
 endif
 call MPI_Allreduce(abs(ios),global_ios,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ier)
 if(present(status))then
   status=global_ios
 else if(global_ios/=0)then
   if(MyID==0)write(*,*)'LNS checkpoint lacks compatible RK4/AB4 integration contract; start a new perturbation run.'
   call MPI_Abort(MPI_COMM_WORLD,98,ier)
 endif
end subroutine
'''+s[end:]
f.write_text(s,encoding='utf-8',newline='\r\n')
for name in ['LNS_Solver_RHS','LNS_BC_update']:
    body=re.search(r'(?im)^  subroutine '+name+r'\b.*?^  end subroutine '+name,s,re.S|re.M).group()
    assert body==(B/(name+'.txt')).read_text(encoding='utf-8'),name
print('Temporal repair written; shared RHS and BC adapter bodies unchanged')
