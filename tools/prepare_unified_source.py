"""Construct a reproducible shared primal from dd59 only (no HEAD sources)."""
from pathlib import Path
import re,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent/'LASTFit_dd59ee8e59a3_baseline/src'
OUT=ROOT/'src'
old=(BASE/'Complete_Flux_un.f90').read_text(encoding='utf-8-sig')
core=old[:old.lower().index('end subroutine completeflux_un')+len('end subroutine completeflux_un')]
helpers=old[old.lower().index('subroutine utoflux_cpg3d1'):]
# Only the scalar thermodynamic/flux algebra helpers are included in AD input;
# all linear difference/communication maps are shared callbacks with exact JVPs.
helper_names=['utoflux_cpg3d1','utocv_cpg1','utocv_tau1','utoflux_tau1']
pieces=[]
for name in helper_names:
    m=re.search(r'(?ims)^\s*subroutine '+name+r'\b.*?^\s*end subroutine '+name+r'\b[^\n]*',helpers)
    assert m,name
    pieces.append(m[0])

names=['ucons_in','shockh_in','shockv_in','rho_free','u_free','v_free','w_free','p_free','rho_pert_tau','u_pert_tau','v_pert_tau','w_pert_tau','p_pert_tau','nx_local','ny_local','nz_local','overlap','gamma','mach_ref','re_ref','csthlnd_ref','pr_ref','laxfrismall','wallsx','wallsy','wallsz','wallsxdxi','wallsydxi','wallszdxi','wallsxdzeta','wallsydzeta','wallszdzeta','wallnormalx','wallnormaly','wallnormalz','wallnormalxdxi','wallnormalydxi','wallnormalzdxi','wallnormalxdzeta','wallnormalydzeta','wallnormalzdzeta','heta','hetadxi','hetadeta','hetadzeta','model','px','pxcount','scheme','twall','r','shockac','shocknormalx','shocknormaly','shocknormalz','shockxtau','q_boundary']
names.append('flow_aux')
header='subroutine sf_coupled_primal('+', &\n &'.join(','.join(names[i:i+6]) for i in range(0,len(names),6))+')\n'
start=core.lower().index('    implicit none')
core=header+core[start:]
core=core.replace('end subroutine completeflux_un','end subroutine sf_coupled_primal')
core=core.replace('nx_local,ny_local,nz_local,overlap,pert_type','nx_local,ny_local,nz_local,overlap,model,px,pxcount,scheme')
core=re.sub(r'    real\(8\),intent\(in\) :: rho_inf[^\n]*\n','    real(8),intent(in) :: twall\n',core)
core=re.sub(r'    real\(8\),intent\(in\) :: finv_inf[^\n]*\n','',core)
# Caller arrays are immutable. The local fields receive all ghost/BC operations.
core=re.sub(r'    real\(8\),intent\(in\) :: ucons0\([^\n]+',lambda m:m[0].replace('ucons0(','ucons_in('),core)
core=re.sub(r'    real\(8\),intent\(in\) :: shockh\([^\n]+',lambda m:m[0].replace('shockh(','shockh_in('),core)
core=re.sub(r'    real\(8\),intent\(in\) :: shockv\([^\n]+',lambda m:m[0].replace('shockv(','shockv_in('),core)
decl='''    real(8) :: ucons0(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out)::flow_aux(65,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8) :: shockh(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8) :: shockv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: q_boundary(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockxtau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8) :: outdxi(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
'''
core=core.replace('    integer::i,j,k,l',decl+'    integer::i,j,k,l')
core=core.replace('    real(8),dimension(:,:),    allocatable::shocknormalx,shocknormaly,shocknormalz','')
core=core.replace('allocatable::shockxtau,shockytau,shockztau','allocatable::shockytau,shockztau')
# Remove output arrays from allocation/deallocation lists (they are caller-owned).
for name in ['shocknormalx','shocknormaly','shocknormalz','shockxtau']:
    core=re.sub(r'\b'+name+r'\(1-overlap:nx_local\+overlap,1-overlap:nz_local\+overlap\),?','',core,flags=re.I) if False else core
    for op in ['allocate','deallocate']:
        pattern=r'(?im)^[ \t]*'+op+r'\(([^\n]*)\)[ \t]*$'
        def remove(m):
            body=m[1]
            if op=='allocate':body=re.sub(r'\b'+name+r'\(1-overlap:nx_local\+overlap,1-overlap:nz_local\+overlap\),?','',body,flags=re.I)
            else:body=re.sub(r'\b'+name+r'\b,?','',body,flags=re.I)
            body=body.strip(', ')
            return ('    '+op+'('+body+')') if body else ''
        core=re.sub(pattern,remove,core)

# All old commented-out forcing and exchange blocks are removed from the AD
# source; live exchange points below are explicit and reproducible.
core='\n'.join(line for line in core.splitlines() if not line.lstrip().startswith('!'))+'\n'
def zero_alloc(m):
    body=m[1]; arr=re.findall(r'(\w+)\s*\(',body)
    return m[0]+'\n'+''.join('    '+name+' = 0.d0\n' for name in arr)
core=re.sub(r'(?im)^[ \t]*allocate\(([^\n]*)\)[ \t]*$',zero_alloc,core)
first=core.lower().index('    allocate(')
core=core[:first]+'''    ucons0=ucons_in
    shockh=shockh_in
    shockv=shockv_in
    r=0.d0
    shockac=0.d0
    shocknormalx=0.d0
    shocknormaly=0.d0
    shocknormalz=0.d0
    shockxtau=0.d0
    outdxi=0.d0
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
    call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
'''+core[first:]

maps={
'calculate_fdxi_surf_ce':'sf_surf_x','calculate_fdzeta_surf_ce':'sf_surf_z',
'calculate_fdxi_ce':'sf_grad_x','calculate_fdeta_ce':'sf_grad_y','calculate_fdzeta_ce_per':'sf_grad_z',
'calculate_fdxi_numvar_up':'sf_up_x','calculate_fdxi_numvar_do':'sf_down_x',
'calculate_fdeta_numvar_up':'sf_up_y','calculate_fdeta_numvar_do':'sf_down_y',
'calculate_fdzeta_numvar_up_per':'sf_up_z','calculate_fdzeta_numvar_do_per':'sf_down_z',
'calculate_fdxi_numvar_ce':'sf_center_x','calculate_fdeta_numvar_ce':'sf_center_y','calculate_fdzeta_numvar_ce_per':'sf_center_z'}
for oldname,newname in maps.items():core=re.sub(r'\b'+oldname+r'\b',newname,core,flags=re.I)
for field,parity in [('shockhdxi',-1),('shockvdxi',-1),('shockhdzeta',1),('shockvdzeta',1)]:
    pat=r'(call sf_surf_[xz]\('+field+r'[^\n]*\))'
    core,n=re.subn(pat,lambda m:m[1]+f'\n    call sf_halo_surface({field},nx_local,nz_local,overlap,{parity})',core,flags=re.I)
    assert n==1,(field,n)
# Correct the full three-dimensional normal-velocity product rule.
core=re.sub(r'shockztaudxi\s*=\s*wallnormalz\(i,k\)\s*\*\s*shockvdxi\(i,k\)',r'shockztaudxi = wallnormalzdxi(i,k)*shockv(i,k) + wallnormalz(i,k)*shockvdxi(i,k)',core,flags=re.I)
for axis in 'xyz':
    core=re.sub(r'shock'+axis+r'taudzeta\s*=\s*wallnormal'+axis+r'\(i,k\)\s*\*\s*shockvdzeta\(i,k\)',f'shock{axis}taudzeta = wallnormal{axis}dzeta(i,k)*shockv(i,k) + wallnormal{axis}(i,k)*shockvdzeta(i,k)',core,flags=re.I)

# Apply the same conservative-state projection in NS and its generated tangent.
at=core.lower().index('    do k=1-overlap, nz_local+overlap\n        do j=1,ny_local',core.lower().index('shockac=0.d0')) if False else core.lower().index('               rho(i,j,k) = ucons0')
at=core.rfind('    do k=',0,at)
projection='''    call sf_project_given_normal(ucons0,shockv,shocknormalx,shocknormaly,shocknormalz, &
      wallnormalx,wallnormaly,wallnormalz,rho_free,u_free,v_free,w_free,p_free, &
      nx_local,ny_local,nz_local,overlap,gamma,mach_ref,twall,model,px,pxcount,scheme)
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    q_boundary=ucons0
'''
core=core[:at]+projection+core[at:]

# Halo exchange points correspond to production operations, including their
# polar parity; split inviscid fluxes preserve the metric-induced split swap.
at=core.lower().index('    call sf_up_x')
core=core[:at]+''.join(f'    call sf_halo_scalar({name},nx_local,ny_local,nz_local,overlap,1)\n' for name in ['u','v','w','t'])+''.join(f'    call sf_halo_vector({name},nx_local,ny_local,nz_local,overlap,0)\n' for name in ['fp','fm','gp','gm','hp','hm'])+core[at:]
at=core.lower().index('    invflux = fpdxi')
outlet='''    call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh, &
      dxidx,dxidy,dxidz,dxidt,fpdxi,fmdxi,nx_local,ny_local,nz_local,overlap, &
      gamma,mach_ref,px,pxcount,outdxi)
    if(px == pxcount-1) then
      fpdxi(:,nx_local,2:ny_local-1,1:nz_local)=outdxi(:,nx_local,2:ny_local-1,1:nz_local) &
        -fmdxi(:,nx_local,2:ny_local-1,1:nz_local)
    endif
'''
core=core[:at]+outlet+core[at:]
at=core.lower().index('    local_temp =')
gradient_halos=''
for name in ['u','v','w','t']:
    for direction,parity in [('dxi',-1),('deta',1),('dzeta',1)]:gradient_halos+=f'    call sf_halo_scalar({name+direction},nx_local,ny_local,nz_local,overlap,{parity})\n'
core=core[:at]+gradient_halos+core[at:]
at=core.lower().index('     call sf_center_x')
core=core[:at]+''.join(f'    call sf_halo_vector({name},nx_local,ny_local,nz_local,overlap,{parity})\n' for name,parity in [('visfhat',1),('visghat',-1),('vishhat',-1)])+core[at:]
at=core.lower().index('  deallocate(x_grid')
auxnames=['rho','u','v','w','p','t','cs','mu']
auxnames += [n+d for n in ['u','v','w','t'] for d in ['dxi','deta','dzeta']]
auxnames += [n+d for n in ['u','v','w','t'] for d in ['dx','dy','dz']]
auxcopy=''.join(f'    flow_aux({i},:,:,:)={name}\n' for i,name in enumerate(auxnames,1))
slot=len(auxnames)+1
for name in ['invf','invg','invh','visf','visg','vish']:
    auxcopy+=f'    flow_aux({slot}:{slot+4},:,:,:)={name}\n';slot+=5
for name in ['bigu_xi','bigu_eta','bigu_zeta']:
    auxcopy+=f'    flow_aux({slot},:,:,:)={name}\n';slot+=1
assert slot==66
core=core[:at]+auxcopy+'''    call sf_halo_vector(r,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockac,nx_local,nz_local,overlap,1)
'''+core[at:]

# Use only owned points for returned RHS and shock acceleration; ghost outputs
# are deterministically supplied by linear communication maps.
pos=core.lower().index('     visflux =')
tail=core[pos:]
tail=tail.replace('do k = 1-overlap,nz_local+overlap','do k = 1,nz_local').replace('do i = 1-overlap,nx_local+overlap','do i = 1,nx_local')
core=core[:pos]+tail

outlet_old=(BASE/'Calculate_Flux.f90').read_text(encoding='utf-8-sig')
m=re.search(r'(?is)subroutine SOLVE_LD_outflow\b.*?end subroutine SOLVE_LD_outflow',outlet_old)
outflow=m[0]
outflow=outflow[outflow.lower().index(' implicit none'):]
outflow=outflow.replace('end subroutine SOLVE_LD_outflow','end subroutine sf_outlet')
outflow=re.sub(r'\b(ik|rk)\b','kind(1.d0)',outflow) if False else outflow
outflow=outflow.replace('integer( kind = ik )','integer').replace('real( kind = rk )','real(8)').replace('_rk','d0').replace('NumVar','5')
outflow=re.sub(r'\bnpx0\b','pxcount',outflow,flags=re.I);outflow=re.sub(r'\bnpx\b','px',outflow,flags=re.I)
outflow=outflow.replace('(P(ic,jc,kc)-P_inf*(Gamma * Mach_Ref * Mach_Ref))/Rho(ic,jc,kc)','(P(ic,jc,kc)-P_inf)/(Rho(ic,jc,kc)*Cs(ic,jc,kc))')
assert 'P_inf*(Gamma' not in outflow
args=['ucons0','rho','u','v','w','p','cs','jaco','invf','invg','invh','dxidx','dxidy','dxidz','dxidt','fpdxi','fmdxi','nx_local','ny','nz_local','overlap','gamma','mach_ref','px','pxcount','invFhatdxi_new']
outh='subroutine sf_outlet('+', &\n &'.join(','.join(args[i:i+6]) for i in range(0,len(args),6))+')\n'
outdecl=''' integer,intent(in)::nx_local,ny,nz_local,overlap,px,pxcount
 real(8),intent(in)::gamma,mach_ref
 real(8)::p_inf
'''
for name in ['rho','u','v','w','p','cs','jaco','dxidx','dxidy','dxidz','dxidt']:outdecl+=f' real(8),intent(in)::{name}(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)\n'
for name in ['ucons0','invf','invg','invh','fpdxi','fmdxi']:outdecl+=f' real(8),intent(in)::{name}(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)\n'
outdecl+=' real(8),intent(out)::invFhatdxi_new(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)\n'
outflow=outh+outflow.replace(' implicit none',' implicit none\n'+outdecl,1)
outflow=outflow.replace('  P_Jinv = 0.0d0','  p_inf=1.d0/(gamma*mach_ref**2)\n  invFhatdxi_new=0.d0\n  P_Jinv = 0.0d0',1)
outflow='\n'.join(line for line in outflow.splitlines() if not line.lstrip().startswith('!'))+'\n'
# Replace the redundant full characteristic reconstruction by its equivalent
# rank-one incoming-acoustic correction. This avoids the two wrong velocity
# entries in the baseline's first three left-eigenvector rows altogether.
outbody=''' real(8)::n(3),vel(3),un,cs0,rho0,mn,pinf,coeff(5),right(5),z(5),g(5),dm(4),ell(5),chi,target
 integer::i,j,k,l,m
 invFhatdxi_new=fpdxi+fmdxi
 if(px /= pxcount-1)return
 i=nx_local
 pinf=1.d0/(gamma*mach_ref**2)
 do k=1,nz_local
 do j=2,ny-1
   n=[dxidx(i,j,k),dxidy(i,j,k),dxidz(i,j,k)]
   n=n/sqrt(sum(n*n))
   vel=[u(i,j,k),v(i,j,k),w(i,j,k)]
   un=sum(vel*n)
   cs0=cs(i,j,k);rho0=rho(i,j,k);mn=un/cs0
   if(mn < 1.d0)then
     dm=0.d0
     do m=0,4
       if(m == 0)then
         chi=25.d0/12.d0
       else if(m == 1)then
         chi=-4.d0
       else if(m == 2)then
         chi=3.d0
       else if(m == 3)then
         chi=-4.d0/3.d0
       else
         chi=.25d0
       endif
       dm=dm+chi*[dxidx(i-m,j,k),dxidy(i-m,j,k),dxidz(i-m,j,k),dxidt(i-m,j,k)]/jaco(i-m,j,k)
     enddo
     g=invf(:,i,j,k)*dm(1)+invg(:,i,j,k)*dm(2)+invh(:,i,j,k)*dm(3)+ucons0(:,i,j,k)*dm(4)
     z=jaco(i,j,k)*(invFhatdxi_new(:,i,j,k)-g)
     ell(1)=cs0/rho0*((gamma-1.d0)*sum(vel**2)/(2.d0*cs0**2)+un/cs0)
     ell(2:4)=-(n+(gamma-1.d0)*vel/cs0)/rho0
     ell(5)=(gamma-1.d0)/(rho0*cs0)
     chi=sum(ell*z)
     target=.25d0*(1.d0-mn**2)*(p(i,j,k)-pinf)/(rho0*cs0)
     right(1)=rho0/(2.d0*cs0)
     right(2:4)=right(1)*(vel-cs0*n)
     right(5)=right(1)*(.5d0*sum(vel**2)+cs0**2/(gamma-1.d0)-cs0*un)
     invFhatdxi_new(:,i,j,k)=invFhatdxi_new(:,i,j,k)+right*(target-chi)/jaco(i,j,k)
   endif
 enddo
 enddo
end subroutine sf_outlet
'''
outflow=outh+' implicit none\n'+outdecl+outbody

def wrap_fortran(source):
    lines=[]
    for line in source.splitlines():
        while len(line)>124 and not line.lstrip().startswith('!'):
            cut=max(line.rfind(',',0,118)+1,line.rfind(' ',0,118))
            assert cut>8,line
            lines.append(line[:cut]+' &')
            line=' & '+line[cut:].lstrip()
        lines.append(line)
    return '\n'.join(lines)+'\n'
(OUT/'Unified_Primal.f90').write_text(wrap_fortran('! Shared nonlinear/AD primal, derived only from dd59.\n'+core+'\n'+'\n'.join(pieces)+'\n'+outflow),encoding='utf-8')
(ROOT/'tools/primal_arguments.json').write_text(json.dumps(names,indent=2),encoding='utf-8')
print('Wrote Unified_Primal.f90:',len(core.splitlines()),'core lines')
