"""Perturb only a copied algebraic wall state to test the acceptance diagnostic."""
from pathlib import Path
import sys,json,shutil
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from interpolate_native_initial import records,write_records,cfg,blocks,sha
root=R/'Long_Calculation_Cases/Optimized_20261126/A01_cylinder_G1';source=root/'jobs/convergence_b00005_cfl2.744/RESU';out=root/'diagnostic_wall_perturbation_NOT_FOR_PRODUCTION';assert not out.exists();out.mkdir()
c=cfg(root/'Config.cfg');first=next(blocks(c));rank,io,ko,ni,nk=first
for p in source.glob('SF_Results*.*sfg'):
 if p.name=='SF_Results00000.flowsfg':
  rr=[a.copy() for a in records(p)];q=rr[0].reshape((5,ni+6,int(c['ny']),nk+6),order='F');q[1,3+min(5,ni-1),0,3]+=1e-3
  write_records(out/p.name,rr)
 else:shutil.copy2(p,out/p.name)
(out/'DIAGNOSTIC_ONLY.json').write_text(json.dumps(dict(scope='Negative control for wall-constraint diagnostic, never a production initial guess',source=str(source),alteration='Add 1e-3 to a single copied Cartesian momentum on j=1; source checkpoint untouched',files={p.name:sha(p) for p in out.glob('SF_Results*.*sfg')}),indent=2),encoding='utf8')
print('Copied-boundary negative control prepared; original native data untouched.')
