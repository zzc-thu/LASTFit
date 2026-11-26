from pathlib import Path
import json,re,hashlib
R=Path(__file__).resolve().parents[1];S=R/'code/LASTFit_implicit_repair/src'
assert (S/'Module_Krylov.f90').read_bytes()==(R/'code/LASTFit_gcl_repair/src/Module_Krylov.f90').read_bytes()
(S/'Module_Krylov.f90').write_bytes((R/'revision/implicit_krylov_module.f90').read_bytes())
p=S/'Module_CFD.f90';s=p.read_text(encoding='utf-8')
old='Nsize = Nx * (Ny - 1) * Nz * NumVar'
assert s.count(old)==1
p.write_text(s.replace(old,'Nsize = nx_local * (Ny - 1) * nz_local * NumVar'),encoding='utf-8')
p=S/'Shared_Production.f90';s=p.read_text(encoding='utf-8')
adapter=s[s.index('subroutine sf_tangent_stage('):]
adapter=adapter.replace('subroutine sf_tangent_stage(qind,hind,vind,rr,rrd,aa,aad,normalxd,normalyd,normalzd,xtd,qbd)',
                        'subroutine sf_implicit_tangent(qind,hind,vind,rrd,aad)')
for name in ['rr','aa','normalxd','normalyd','normalzd','xtd','qbd']:
    adapter=re.sub(r'real\(8\),intent\(out\)::'+name+r'\(', 'real(8)::'+name+'(',adapter)
adapter=adapter.replace('qin=ucons0_steady;hin=shockh_steady;vin=shockv_steady','qin=uconsOld;hin=shockh_old;vin=shockv_old')
a=adapter.index(' forced(1,:,:,:)=');b=adapter.index(' call sf_coupled_primal_d',a)
adapter=adapter[:a]+adapter[b:]
assert 'end subroutine sf_tangent_stage' in adapter
adapter=adapter.replace('end subroutine sf_tangent_stage','end subroutine sf_implicit_tangent')
p.write_text(s+'\n! Frozen steady-state AD action for the implicit Krylov operator.\n'+adapter,encoding='utf-8')
p=S/'Module_DPLUR.f90';s=p.read_text(encoding='utf-8')
mark='  ! The first step for a DPLUR iteration is to calculate the flux '
assert s.count(mark)==1
s=s.replace(mark,'''  ! Legacy analytic derivatives are approximate line-matrix coefficients only.
  ! Populate them, then restore conservative geometry and physical caches.
  if(ModelType == 1)then
    call Calculate_Jaco_Implicit
  else
    call Singular_Calculate_Jaco_Implicit
  endif
'''+mark)
a=s.index('  ! Here we recalculate the Jacobian matrix again',s.index('subroutine DPLUR_Solver'))
b=s.index('end subroutine DPLUR_Solver',a)
s=s[:a]+'''  ! Never leave legacy analytic metrics active at the accepted state.
  call Calculate_Flux

'''+s[b:]
p.write_text(s,encoding='utf-8')
p=S/'main.f90';s=p.read_text(encoding='utf-8')
s=s.replace('only: GMRES_iteration,Gmres_SF_Solver','only: GMRES_iteration,Gmres_SF_Solver,validate_solver_options')
s=s.replace('  call Read_Para','  call Read_Para\n  call validate_solver_options',1)
a=s.index('   CASE( MultiGridMethods )');b=s.index('   END SELECT',a)
s=s[:a]+'   CASE( MultiGridMethods )\n    call validate_solver_options\n\n'+s[b:]
p.write_text(s,encoding='utf-8')
parent=json.loads((S.parent/'parent_revision.json').read_text(encoding='utf-8'))
changed=[]
for p in S.glob('*.f90'):
    key='src/'+p.name;v=hashlib.sha256(p.read_bytes()).hexdigest()
    if parent['parent_source_hashes'].get(key)!=v:changed.append(dict(path=key,sha256=v))
(S.parent/'implicit_changes.json').write_text(json.dumps(changed,indent=2),encoding='utf-8')
print(json.dumps(changed,indent=2))
