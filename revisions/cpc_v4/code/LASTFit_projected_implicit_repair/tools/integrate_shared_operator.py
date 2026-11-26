"""Integrate only dd59-derived shared primal/tangent into production entry points."""
from pathlib import Path
import re,json
root=Path(__file__).resolve().parents[1];src=root/'src';base=root.parent/'LASTFit_dd59ee8e59a3_baseline/src'
names=json.loads((root/'tools/primal_arguments.json').read_text())
active=set(names[:13]);outactive={'r','shockac','shocknormalx','shocknormaly','shocknormalz','shockxtau','q_boundary'}
mapping=dict(ucons_in='qin',shockh_in='hin',shockv_in='vin',ny_local='ny',model='ModelType',px='npx',pxcount='npx0',scheme='Select_Scheme',r='rr',shockac='aa',shocknormalx='normalx',shocknormaly='normaly',shocknormalz='normalz',shockxtau='xt',q_boundary='qb',flow_aux='aux')
for j,name in enumerate(names[3:13],1):mapping[name]=f'force({j},:,:,:)'
def call(d=False):
    args=[]
    for name in names:
        val=mapping.get(name,name);args.append(val)
        if d and name in active|outactive:
            if name in names[3:13]:delta=val.replace('force(','forced(')
            else:delta=dict(ucons_in='qind',shockh_in='hind',shockv_in='vind',r='rrd',shockac='aad',shocknormalx='normalxd',shocknormaly='normalyd',shocknormalz='normalzd',shockxtau='xtd',q_boundary='qbd')[name]
            args.append(delta)
    return ' call sf_coupled_primal'+('_d' if d else '')+'( &\n & '+', &\n & '.join(','.join(args[i:i+5]) for i in range(0,len(args),5))+')\n'
uses=''' use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
'''
shape='(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)'
surf='(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)'
volume='(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)'
force_decl=' real(8)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)\n'
getforce=''' force=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 if(AnalysisType == Unsteady_NS_Analysis)then
 force(1,:,:,:)=rho_free;force(2,:,:,:)=u_free;force(3,:,:,:)=v_free
 force(4,:,:,:)=w_free;force(5,:,:,:)=p_free
 force(6,:,:,:)=rho_pert_tau;force(7,:,:,:)=u_pert_tau;force(8,:,:,:)=v_pert_tau
 force(9,:,:,:)=w_pert_tau;force(10,:,:,:)=p_pert_tau
 endif
'''
bridge='''! Production adapters. Both residual and LNS call the same explicit primal.
subroutine sf_stage_apply
'''+uses+force_decl+f''' real(8)::qin{shape},hin{surf},vin{surf},rr{shape},aa{surf},qb{shape}
 real(8)::normalx{surf},normaly{surf},normalz{surf},xt{surf}
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 call Calculate_Jaco
 qin=ucons0;hin=shockh;vin=shockv
'''+getforce+call()+''' ucons0=qb;dUcons0=rr;shockac=aa
 shocknormalx=normalx;shocknormaly=normaly;shocknormalz=normalz;shockxtau=xt
'''
auxnames=['rho','u','v','w','p','t','cs','mu']
auxnames += [n+d for n in ['u','v','w','t'] for d in ['dxi','deta','dzeta']]
auxnames += [n+d for n in ['u','v','w','t'] for d in ['dx','dy','dz']]
for i,n in enumerate(auxnames,1):bridge+=f' {n}=aux({i},:,:,:)\n'
slot=len(auxnames)+1
for n in ['invf','invg','invh','visf','visg','vish']:
    bridge+=f' {n}=aux({slot}:{slot+4},:,:,:)\n';slot+=5
for n in ['bigu_xi','bigu_eta','bigu_zeta']:
    bridge+=f' {n}=aux({slot},:,:,:)\n';slot+=1
bridge+='end subroutine sf_stage_apply\n\n'
bridge+='subroutine sf_project_global\n'+uses+force_decl+' integer::i,j,k\n'+getforce+''' call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
 call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
 call sf_project_given_normal(ucons0,shockv,shocknormalx,shocknormaly,shocknormalz, &
   wallnormalx,wallnormaly,wallnormalz,force(1,:,:,:),force(2,:,:,:),force(3,:,:,:),force(4,:,:,:),force(5,:,:,:), &
   nx_local,ny,nz_local,overlap,gamma,mach_ref,twall,ModelType,npx,npx0,Select_Scheme)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
 do k=1-overlap,nz_local+overlap
 do j=1,ny
 do i=1-overlap,nx_local+overlap
 rho(i,j,k)=ucons0(1,i,j,k)
 u(i,j,k)=ucons0(2,i,j,k)/rho(i,j,k);v(i,j,k)=ucons0(3,i,j,k)/rho(i,j,k)
 w(i,j,k)=ucons0(4,i,j,k)/rho(i,j,k)
 p(i,j,k)=(gamma-1.d0)*(ucons0(5,i,j,k)-.5d0*rho(i,j,k)*(u(i,j,k)**2+v(i,j,k)**2+w(i,j,k)**2))
 t(i,j,k)=gamma*mach_ref**2*p(i,j,k)/rho(i,j,k)
 cs(i,j,k)=sqrt(gamma*p(i,j,k)/rho(i,j,k))
 bigu_xi(i,j,k)=u(i,j,k)*dxidx(i,j,k)+v(i,j,k)*dxidy(i,j,k)+w(i,j,k)*dxidz(i,j,k)+dxidt(i,j,k)
 bigu_eta(i,j,k)=u(i,j,k)*detadx(i,j,k)+v(i,j,k)*detady(i,j,k)+w(i,j,k)*detadz(i,j,k)+detadt(i,j,k)
 bigu_zeta(i,j,k)=u(i,j,k)*dzetadx(i,j,k)+v(i,j,k)*dzetady(i,j,k)+w(i,j,k)*dzetadz(i,j,k)+dzetadt(i,j,k)
 enddo
 enddo
 enddo
end subroutine sf_project_global

subroutine sf_tangent_stage(qind,hind,vind,rr,rrd,aa,aad,normalxd,normalyd,normalzd,xtd,qbd)
'''+uses
for n,sh,intent in [('qind',shape,'in'),('hind',surf,'in'),('vind',surf,'in'),('rr',shape,'out'),('rrd',shape,'out'),('aa',surf,'out'),('aad',surf,'out'),('normalxd',surf,'out'),('normalyd',surf,'out'),('normalzd',surf,'out'),('xtd',surf,'out'),('qbd',shape,'out')]:bridge+=f' real(8),intent({intent})::{n}{sh}\n'
bridge+=force_decl+f''' real(8)::forced(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::qin{shape},hin{surf},vin{surf},qb{shape}
 real(8)::normalx{surf},normaly{surf},normalz{surf},xt{surf}
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 qin=ucons0_steady;hin=shockh_steady;vin=shockv_steady
 force=0.d0;forced=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 forced(1,:,:,:)=rho_free-rho_inf;forced(2,:,:,:)=u_free-u_inf;forced(3,:,:,:)=v_free-v_inf
 forced(4,:,:,:)=w_free-w_inf;forced(5,:,:,:)=p_free-p_inf
 forced(6,:,:,:)=rho_pert_tau;forced(7,:,:,:)=u_pert_tau;forced(8,:,:,:)=v_pert_tau
 forced(9,:,:,:)=w_pert_tau;forced(10,:,:,:)=p_pert_tau
'''+call(True)+'end subroutine sf_tangent_stage\n'
def wrap(source):
    result=[]
    for line in source.splitlines():
        while len(line)>124 and not line.lstrip().startswith('!'):
            cut=max(line.rfind(',',0,118)+1,line.rfind(' ',0,118))
            assert cut>8,line
            result.append(line[:cut]+' &');line=' & '+line[cut:].lstrip()
        result.append(line)
    return '\n'.join(result)+'\n'
(src/'Shared_Production.f90').write_text(wrap(bridge),encoding='utf-8')

# Preserve an independent corrected dd59 implementation for E0 tests only.
ref=(base/'Calculate_Flux.f90').read_text(encoding='utf-8-sig')
ref=re.sub(r'\bCalculate_Flux\b','Calculate_Flux_reference',ref,flags=re.I)
ref=re.sub(r'\bSOLVE_LD_outflow\b','SOLVE_LD_outflow_reference',ref,flags=re.I)
ref=ref.replace('(P(ic,jc,kc)-P_inf*(Gamma * Mach_Ref * Mach_Ref))/Rho(ic,jc,kc)','(P(ic,jc,kc)-P_inf)/(Rho(ic,jc,kc)*Cs(ic,jc,kc))')
ref=ref.replace('P_Jinv(2,2) = (gamma -1.d0)*V(ic,jc,kc)','P_Jinv(2,2) = (gamma -1.d0)*U(ic,jc,kc)')
ref=ref.replace('P_Jinv(3,2) = (gamma -1.d0)*W(ic,jc,kc)','P_Jinv(3,2) = (gamma -1.d0)*U(ic,jc,kc)')
ref+='\n'+re.sub(r'\bUpdate_Variables\b','Update_Variables_reference',(base/'Update_Variables.f90').read_text(encoding='utf-8-sig'),flags=re.I)
sfitting=(base/'Module_SFitting.f90').read_text(encoding='utf-8-sig')
m=re.search(r'(?ims)^SUBROUTINE Calculate_ShockAC3D_unsteady\b.*?^END SUBROUTINE Calculate_ShockAC3D_unsteady',sfitting);assert m
ref+='\n'+re.sub(r'\bCalculate_ShockAC3D_unsteady\b','ShockAC_reference',m[0],flags=re.I)
original_flux=(base/'Calculate_Flux.f90').read_text(encoding='utf-8-sig')
m=re.search(r'(?ims)^subroutine SOLVE_LD_outflow\b.*?^end subroutine SOLVE_LD_outflow\b',original_flux);assert m
ref+='\n'+re.sub(r'\bSOLVE_LD_outflow\b','SOLVE_LD_outflow_baseline',m[0],flags=re.I)
(root/'tests/production_reference.f90').write_text(ref,encoding='utf-8')

(src/'Calculate_Flux.f90').write_text('''! Shared explicit primal is the only production residual implementation.
subroutine Calculate_Flux
 implicit none
 call sf_stage_apply
end subroutine Calculate_Flux
''',encoding='utf-8')
(src/'Update_Variables.f90').write_text('''! Apply the same projection differentiated inside the coupled primal.
subroutine Update_Variables
 implicit none
 call sf_project_global
end subroutine Update_Variables
''',encoding='utf-8')

# Correct all generic geometry entry points, including unsteady RK stages.
jaco=(base/'Calculate_Jaco.f90').read_text(encoding='utf-8-sig')
for name,target in [('Calculate_Jaco','Singular_Calculate_Jaco'),('Calculate_Jaco_Implicit','Singular_Calculate_Jaco_Implicit')]:
    m=re.search(r'(?ims)^subroutine '+name+r'\b.*?^end subroutine '+name+r'\b',jaco);assert m
    block=m[0].replace('use SF_CFD_Global,only: nx_local,nz_local,Ny','use SF_CFD_Global,only: nx_local,nz_local,Ny,ModelType')
    assert 'ModelType' in block
    at=block.lower().index('  ! remeshing')
    block=block[:at]+f'  if(ModelType /= 1)then\n    call {target}\n    return\n  endif\n'+block[at:]
    jaco=jaco[:m.start()]+block+jaco[m.end():]
(src/'Calculate_Jaco.f90').write_text(jaco,encoding='utf-8')

# Explicit shock acceleration must come from the same coupled evaluation.
for name in ['Calculate_ShockAC3D','Calculate_ShockAC3D_unsteady']:
    pattern=r'(?ims)^SUBROUTINE '+name+r'\b.*?^END SUBROUTINE '+name+r'\b'
    sfitting,n=re.subn(pattern,f'SUBROUTINE {name}\n implicit none\n call sf_stage_apply\nEND SUBROUTINE {name}',sfitting);assert n==1
# Retain the baseline approximate implicit Jacobian, but return the exact
# common residual/acceleration after constructing those preconditioner arrays.
sfitting=sfitting.replace('END SUBROUTINE Calculate_ShockAC3D_Implicit',' call sf_stage_apply\nEND SUBROUTINE Calculate_ShockAC3D_Implicit',1)
(src/'Module_SFitting.f90').write_text(sfitting,encoding='utf-8')

lns=(base/'Module_LNS.f90').read_text(encoding='utf-8-sig')
# Replace the old independently generated tangent entry point and its BC path.
start=lns.index('     call COMPLETEFLUX_UN_D(');end=lns.index('\n  end subroutine LNS_Solver_RHS',start)
lns=lns[:start]+'''    block
      real(rk)::qproject(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
      call sf_tangent_stage(ucons0d_local,shockHd_local,shockvd_local,R_local,Rd_local, &
        shockAc_local,shockAcd_local,shocknormalxd_local,shocknormalyd_local,shocknormalzd_local,shockXtaud_local,qproject)
    end block
'''+lns[end:]
m=re.search(r'(?ims)^  subroutine LNS_shockBC\b.*?^  end subroutine LNS_shockBC\b',lns);assert m
lns=lns[:m.start()]+'  ! Shock and wall tangents are supplied by sf_tangent_stage.\n'+lns[m.end():]
m=re.search(r'(?ims)^  subroutine LNS_BC_update\b.*?^  end subroutine LNS_BC_update\b',lns);assert m
newbc='''  subroutine LNS_BC_update(LNS_shockHp_local,LNS_shockVp_local,Iter)
    implicit none
    integer(ik),intent(in)::Iter
    real(rk),intent(in)::LNS_shockHp_local(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk),intent(in)::LNS_shockVp_local(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk)::rr(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::rrd(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::qb(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk)::aad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    integer::ic,jc,kc
    call sf_tangent_stage(LNS_CVp0,LNS_shockHp_local,LNS_shockVp_local,rr,rrd,aa,aad, &
       shocknormalxd,shocknormalyd,shocknormalzd,shockXtaud,qb)
    LNS_CVp0=qb
    do kc=1-overlap,nz_local+overlap
    do jc=1,Ny
    do ic=1-overlap,nx_local+overlap
      call CVtoU_pert(Rho0(ic,jc,kc),U0(ic,jc,kc),V0(ic,jc,kc),W0(ic,jc,kc),P0(ic,jc,kc), &
         LNS_CVp0(:,ic,jc,kc),Rho_pert(ic,jc,kc),U_pert(ic,jc,kc),V_pert(ic,jc,kc),W_pert(ic,jc,kc),P_pert(ic,jc,kc))
      T_pert(ic,jc,kc)=(Gamma*Mach_Ref**2*P_pert(ic,jc,kc)-Rho_pert(ic,jc,kc)*T0(ic,jc,kc))/Rho0(ic,jc,kc)
    enddo
    enddo
    enddo
  end subroutine LNS_BC_update'''
lns=lns[:m.start()]+newbc+lns[m.end():]
# The forcing seed is evaluated on the fixed base geometry; no frequency,
# wavenumber, sampling controls or post-processing are changed.
at=lns.index('SUBROUTINE Calculate_freestream(Iter)')
part=lns[at:].replace('x_grid(i,j,k)','x_grid_steady(i,j,k)').replace('shockxtau(i,k)','shockxtau_steady(i,k)')
# Initialize all upstream fields, including halos and unused interior rows.
pos=part.index('     j = ny')
part=part[:pos]+'''     rho_free=rho_inf;u_free=u_inf;v_free=v_inf;w_free=w_inf;p_free=p_inf;t_free=1.d0
     rho_pert_tau=0.d0;u_pert_tau=0.d0;v_pert_tau=0.d0;w_pert_tau=0.d0;p_pert_tau=0.d0
'''+part[pos:]
lns=lns[:at]+part
(src/'Module_LNS.f90').write_text(lns,encoding='utf-8')

# Use the existing forcing formula before evaluating each coupled stage.
rk=(base/'Module_RK4.f90').read_text(encoding='utf-8-sig')
at=rk.lower().index('subroutine IncreamentRK4_unsteady'.lower())
first,part=rk[:at],rk[at:]
pat=r'(?is)([ \t]*CALL Calculate_Flux[^\n]*\n)(.*?)([ \t]*CALL Calculate_ShockAC3D_unsteady)'
def reorder(m):return m[2]+m[1]+m[3]
part,n=re.subn(pat,reorder,part);assert n==4,n
(src/'Module_RK4.f90').write_text(first+part,encoding='utf-8')

# Build only the shared generated tangent. Old copies remain readable beside
# the immutable baseline, but cannot silently enter the production executable.
make=(base/'Makefile').read_text(encoding='utf-8-sig')
oldnames=['Complete_Flux_un_d','CompleteFlux_D_mpi','LNS_shockBC_d']
for name in oldnames:
    make=re.sub(r'(?m)^[ \t]*'+name+r'\.o\\\n','',make)
    make=re.sub(r'(?m)^'+name+r'\.o:[^\n]*\n\t[^\n]*\n','',make)
newnames=['Shared_Linear_Maps','Shared_Boundary','Unified_Primal','Shared_Boundary_d','Unified_Primal_d','Shared_Production']
make=make.replace('OBJS = util.o\\','OBJS = '+''.join(n+'.o\\\n\t\t' for n in newnames)+'util.o\\',1)
for n in newnames:
    deps=' Module_CFD.o Module_Parallel.o Module_FD_5th.o Module_FD_1st.o' if n=='Shared_Linear_Maps' else (' Module_CFD.o Module_Parallel.o' if n=='Shared_Production' else '')
    make+=f'\n{n}.o: {n}.f90{deps}\n\t$(FC) $(FLFLAGS) -c {n}.f90\n'
(src/'Makefile').write_text(make,encoding='utf-8')
print('Integrated shared production, LNS and boundary entry points; saved independent corrected dd59 reference for tests.')
