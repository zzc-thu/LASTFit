"""Verify checkpoint I/O identity and boundary-constraint negative control."""
from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
from interpolate_native_initial import cfg,load,np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def metrics(p):
 with p.open(encoding='utf-8-sig') as f:return {r['quantity']:float(r['value']) for r in csv.DictReader(f)}
A=R/'Long_Calculation_Cases/Optimized_20261126/A01_cylinder_G1';c=cfg(A/'Config.cfg')
old=load(A/'jobs/high_cfl128_pilot_01/RESU',c)
new=load(A/'jobs/final_checkpoint_io_test_01/RESU',c)
initial=load(A/'jobs/high_cfl16_pilot_01/RESU',c)
errors={k:float(np.max(np.abs(a-b))) for k,a,b in zip(['Q','XYZ','H','V'],old[:4],new[:4])}
assert max(errors.values())==0,errors
change=float(np.max(np.abs(new[0]-initial[0])));assert change>0
record=read(A/'jobs/final_checkpoint_io_test_01/run_record.json');assert record['exit_code']==0 and record['native_iterations_completed']==10
testcfg=cfg(A/'jobs/final_checkpoint_io_test_01/Config.cfg');assert testcfg['stepswritedata']>testcfg['totaltimesteps']
exe=R/'code/LASTFit_portability_repair/build_optimized_R18/SFSolver.exe';assert record['exe_sha256']==sha(exe)
out=dict(status='PASS',scope='Final steady save only: identical ten-step physical state with old/new executable; save verified when periodic export never occurs. No convergence implied.',physical_state_max_absolute_difference=errors,physical_Q_change_from_initial=change,new_executable_sha256=sha(exe),new_run=str(A/'jobs/final_checkpoint_io_test_01'),old_run=str(A/'jobs/high_cfl128_pilot_01'))
(R/'revision/final_steady_checkpoint_checks.json').write_text(json.dumps(out,indent=2),encoding='utf8')
gate=read(R/'revision/optimized_build_probe_checks.json');gate['before_final_checkpoint_io_patch_executable_sha256']=gate['optimized_executable_sha256'];gate['optimized_executable_sha256']=sha(exe);gate['io_only_extension_checks']='revision/final_steady_checkpoint_checks.json'
(R/'revision/optimized_build_probe_checks.json').write_text(json.dumps(gate,indent=2),encoding='utf8')
control=metrics(A/'jobs/boundary_negative_control_probe_01/probe_metrics.csv');base=metrics(A/'jobs/independent_high16_probe_01/probe_metrics.csv')
bc=max(control[f'projection_scaled_change_{i}'] for i in range(1,6));bb=max(base[f'projection_scaled_change_{i}'] for i in range(1,6));assert bc>1e-4 and bb<1e-12
out=dict(status='PASS',scope='Raw checkpoint boundary projection catches deliberately perturbed copied wall; independent DOFs exclude algebraic boundary PDE rows while raw maxima remain reported.',baseline_projection_change=bb,negative_control_projection_change=bc,negative_control_is_production=False,acceptance_probe_sha256=sha(exe.with_name('steady_acceptance_probe.exe')),probe_source_sha256=sha(R/'code/LASTFit_portability_repair/tests/steady_acceptance_probe.f90'))
(R/'revision/steady_acceptance_diagnostic_checks.json').write_text(json.dumps(out,indent=2),encoding='utf8');print(json.dumps(out,indent=2))
