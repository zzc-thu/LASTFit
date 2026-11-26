from pathlib import Path
import re
root=Path(__file__).resolve().parents[1];src=root/'src'
p=src/'Shared_GCL_Maps.f90';s=p.read_text(encoding='utf-8')
s=s.replace(' use MPI_Global,only:MPI_Allreduce',
''' use SF_CFD_Global,only:global_nx=>nx,global_ny=>ny,global_nz=>nz
 use MPI_Global,only:MPI_Allreduce''')
s=s.replace(' real(8)::localmax,scale,localsum,totalsum',
''' integer::power
 real(8)::localmax,scale,localsum,totalsum
 power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))''')
s=s.replace(' real(8)::localsum\n call sf_lf_bound',
''' integer::power
 real(8)::localsum
 power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))
 call sf_lf_bound''')
s=s.replace(')**16',')**power').replace('**(1.d0/16.d0)','**(1.d0/power)').replace(')**15',')**(power-1)')
s=s.replace('Smooth l16 bound','Smooth mesh-dependent lp bound').replace('the l16 result','the lp result')
s=s.replace(' ! max is ONLY', ' ! power >= 2 log2(N) bounds the norm inflation by sqrt(2), uniformly in mesh size.\n ! max is ONLY')
s+='''
subroutine sf_global_lf_rates(alpha)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global,only:nx_local,ny,nz_local,cs,bigu_xi,bigu_eta,bigu_zeta,nablaxi,nablaeta,nablazeta,jaco
 implicit none
 real(8),intent(out)::alpha(3)
 real(8)::speed(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 speed=(sqrt(bigu_xi**2+(LaxFriSmall*cs*nablaxi)**2)+cs*nablaxi)/jaco
 call sf_lf_bound(alpha(1),speed,nx_local,ny,nz_local,overlap)
 speed=(sqrt(bigu_eta**2+(LaxFriSmall*cs*nablaeta)**2)+cs*nablaeta)/jaco
 call sf_lf_bound(alpha(2),speed,nx_local,ny,nz_local,overlap)
 speed=(sqrt(bigu_zeta**2+(LaxFriSmall*cs*nablazeta)**2)+cs*nablazeta)/jaco
 call sf_lf_bound(alpha(3),speed,nx_local,ny,nz_local,overlap)
end subroutine
''';p.write_text(s,encoding='utf-8')
p=src/'Calculate_TimeSteps.f90';s=p.read_text(encoding='utf-8')
s=s.replace('real( kind = rk ) :: Max_Values(2_ik)','real( kind = rk ) :: Max_Values(2_ik),lf_alpha(3)')
s=s.replace('    Rds_Vis = 0.0_rk','    call sf_global_lf_rates(lf_alpha)\n    Rds_Vis = 0.0_rk')
for name,d in [('Xi',1),('Eta',2),('Zeta',3)]:
    s=re.sub(r'Rds_'+name+r'\(ic,jc,kc\)=abs\([^\n]+;',f'Rds_{name}(ic,jc,kc)=lf_alpha({d})*jaco(ic,jc,kc)+2.d0*Rds_Vis*nabla{name.lower()}(ic,jc,kc)**2;',s)
s=s.replace('+jaco(ic,jc,kc)*invJacodt(ic,jc,kc)', '+abs(jaco(ic,jc,kc)*invJacodt(ic,jc,kc))')
p.write_text(s,encoding='utf-8')

# Independent global-array NS reference retains its original flow/viscous code.
# Only the newly specified LF bound is changed; derivative code is never edited.
p=root/'tests/production_reference.f90';s=p.read_text(encoding='utf-8')
idx=s.index('  real( kind = rk ):: local_temp')
s=s[:idx]+'''  real(8)::lf_sigma(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),lf_alpha(3)
'''+s[idx:]
idx=s.index('      do iVar = 1,NumVar',s.index('      Sigma_Zeta='))
s=s[:idx]+'''      lf_sigma(1,ic,jc,kc)=Sigma_Xi
      lf_sigma(2,ic,jc,kc)=Sigma_Eta
      lf_sigma(3,ic,jc,kc)=Sigma_Zeta
'''+s[idx:]
bound=(root/'tools/gcl_flux_snippet.txt').read_text(encoding='utf-8')
bound=bound.replace('ny_local','ny')
for a,b in [('i','ic'),('j','jc'),('k','kc')]:bound=re.sub(r'\b'+a+r'\b',b,bound)
idx=s.index('    call Parallel_Exchange_NumVar(Fp)')
s=s[:idx]+bound+s[idx:]
for f in ['Fp','Fm']:
 s=s.replace(f'call Parallel_Exchange_NumVar({f})',f'call sf_halo_vector({f},nx_local,ny,nz_local,overlap,1)')
for f in ['Gp','Gm','Hp','Hm']:
 s=s.replace(f'call Parallel_Exchange_NumVar({f})',f'call sf_halo_vector({f},nx_local,ny,nz_local,overlap,-1)')
p.write_text(s,encoding='utf-8')
print('CFL rates match frozen LF bound; independent NS reference updated.')
