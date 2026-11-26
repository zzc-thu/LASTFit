"""One-time documented continuation from completed high-CFL native pilot."""
from pathlib import Path
import sys,json,shutil
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from run_cylinder_grid_convergence import D,O,read,dump,metrics,sha,EXE,PROBE
p=D/'A01_cylinder_G1_progress.json';s=read(p)
assert s.get('diagnostic_transition') is None,'Already migrated; use controller --resume'
backup=R/'revision/history/pre_independent_dof_controller_20261126';backup.mkdir(exist_ok=True)
shutil.copy2(p,backup/p.name)
root=O/'A01_cylinder_G1';seed=root/'jobs/high_cfl1024_pilot_01/RESU';m=metrics(root/'jobs/independent_high1024_probe_01/probe_metrics.csv')
assert read(seed.parent/'run_record.json')['exit_code']==0
for item in s['history']:item['rhs_scope']='legacy_raw_all_owned_including_algebraic_rows'
s['history'].append(dict(batch=5,status='legacy_batch_completed',run=str(root/'jobs/convergence_b00005_cfl2.744'),rhs_scope='not_used_for_independent_acceptance'))
s['history'].append(dict(batch='verified_high_cfl_pilots',status='continued_not_yet_accepted',run=str(seed.parent),rhs_scope='independent_physical_DOF',rhs_max=max(m[f'independent_scaled_rhs_{i}'] for i in range(1,6)),shock_velocity=m['shock_velocity_max'],shock_acceleration=m['shock_acceleration_max'],boundary_projection_change=max(m[f'projection_scaled_change_{i}'] for i in range(1,6))))
s.update(status='ready_to_resume',checkpoint=str(seed),next_batch=6,next_cfl=1024.,accepted=False,diagnostic_transition='Separate independent equations, raw checkpoint BC projection and shock H/V constraints; legacy raw norms retained separately.',completed_iterations_before_resume=550,exe_sha256=sha(EXE),probe_sha256=sha(PROBE))
dump(p,s)
dump(D/'control.json',dict(batch_steps=20,max_cfl=8192.,pause_after_batch=False))
print(str(seed))
