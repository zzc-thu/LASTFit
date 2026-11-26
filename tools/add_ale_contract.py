from pathlib import Path
p=Path(__file__).resolve().parents[1]/'tests/native_taylor.f90'
s=p.read_text(encoding='utf-8').replace('localerr(4),err(4)','localerr(6),err(6)')
marker=' call MPI_Allreduce(localerr,err,4,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)'
new=''' ! Euler eigenvectors use physical velocity; branch and pressure target use ALE speed.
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
 call MPI_Allreduce(localerr,err,6,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)'''
assert marker in s;s=s.replace(marker,new,1)
s=s.replace("supersonic_pass_through_max_error,baseline_equilibrium_violation'", "supersonic_pass_through_max_error,baseline_equilibrium_violation,ALE_relaxation_max_error,ALE_supersonic_pass_through_max_error'")
s=s.replace('if(maxval(err(1:3)) > 1.d-12 .or. err(4) < 1.d-6)', 'if(maxval(err(1:3)) > 1.d-12 .or. maxval(err(5:6)) > 1.d-12 .or. err(4) < 1.d-6)')
p.write_text(s,encoding='utf-8')
p=Path(__file__).with_name('analyze_native_suite.py');s=p.read_text(encoding='utf-8')
s=s.replace("'supersonic_pass_through_max_error']", "'supersonic_pass_through_max_error','ALE_relaxation_max_error','ALE_supersonic_pass_through_max_error']")
p.write_text(s,encoding='utf-8')
print('Added ALE inlet-characteristic target and supersonic pass-through contracts.')
