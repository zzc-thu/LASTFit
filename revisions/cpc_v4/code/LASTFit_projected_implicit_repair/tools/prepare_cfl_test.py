from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'tests/native_taylor.f90').read_text(encoding='utf-8')
start=s.index(' call evaluate(q,h,vsh,force,r0,a0,qb0)')
s=s[:start]
s=s.replace('program native_taylor','program native_cfl',1)
pos=s.index(' implicit none',s.index('program native_cfl'))+len(' implicit none')
s=s[:pos]+'''
 real(8)::cfl_local(5),cfl_global(5),cfl_min(5),stable_cfl
'''+s[pos:]
s+=''' ucons0=q;shockh=h;shockv=vsh;AnalysisType=2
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
 if(cfl_min(5)<=0.d0 .or. maxval(abs(cfl_global(5)-cfl_min(5)))>1.d-14)call MPI_Abort(MPI_COMM_WORLD,98,ierr)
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
'''
s=s.replace('maxval(abs(cfl_global(5)-cfl_min(5)))','abs(cfl_global(5)-cfl_min(5))')
(root/'tests/native_cfl.f90').write_text(s,encoding='utf-8')
print('Prepared native production timestep/CFL contract from the same fixture.')
