from pathlib import Path
R=Path(__file__).resolve().parents[1];repo=R/'code/LASTFit_implicit_repair'
s=(repo/'tests/native_taylor_resolved.f90').read_text(encoding='utf-8')
s=s[:s.index(' call evaluate(q,h,vsh,force,r0,a0,qb0)')]
s=s.replace('program native_taylor','program native_implicit')
s=s.replace(' use native_fixture_eval',' use native_fixture_eval\n use Krylov_SubSpace,only:gmres,norm_vec,LinearOperatorAX,FormRHS,GMRES_iteration, &\n   last_linear_residual,validate_solver_options,InnerGmresTol\n use DPLUR,only:DPLUR_Solver',1)
s=s.replace(' nx=24;ny=17;nz=16',' nx=12;ny=9;nz=8').replace('if(ModelType == 1) nx=25','if(ModelType == 1) nx=13')
s+=(R/'revision/native_implicit_checks.inc').read_text(encoding='utf-8')
# Fortran allows one level of internal procedures: put helper callbacks at
# program scope and their shared data in the program declarations.
s=s.replace(' real(8)::ycoord,zcoord,profile,equivalence(2)',' real(8)::ycoord,zcoord,profile,equivalence(2)\n real(8)::diag_test(7)\n integer::unit0')
s=s.replace('real(8)::bb(7),xx(7),xxknown(7),diag(7),err','real(8)::bb(7),xx(7),xxknown(7),err')
s=s.replace('integer::ii,jj,kk,ll,idx,stat,unit0,test0,analysis_save,solver_save,precon_save',
            'integer::ii,jj,kk,ll,idx,stat,test0,analysis_save,solver_save,precon_save')
s=s.replace(' if(MyID==0)close(unit0)\n contains',' if(MyID==0)close(unit0)\n end subroutine run_implicit_checks')
s=s.replace(' end subroutine run_implicit_checks\n\n subroutine dump_vector','\n subroutine dump_vector')
(repo/'tests/native_implicit.f90').write_text(s,encoding='utf-8')
print('Native implicit driver generated from the unchanged geometric fixture.')
