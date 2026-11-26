from pathlib import Path
import json,csv,math,hashlib
R=Path(__file__).resolve().parents[1];O=R/'Long_Calculation_Cases/Optimized_20261126'
def metrics(p):
 with p.open(encoding='utf-8-sig') as f:return {r['quantity']:float(r['value']) for r in csv.DictReader(f)}
def main():
 b=O/'P01_cylinder_RK4_cold/jobs';a=metrics(b/'checked_cold_probe_02/probe_metrics.csv');c=metrics(b/'optimized_cold_probe_01/probe_metrics.csv')
 assert a.keys()==c.keys()
 errors={k:abs(a[k]-c[k])/max(1,abs(a[k])) for k in a};assert max(errors.values())<=1e-10
 warm=metrics(O/'A01_cylinder_G1/jobs/optimized_interpolated_probe_01/probe_metrics.csv')
 assert all(math.isfinite(v) for v in warm.values()) and min(warm[k] for k in ['min_J','min_H','min_rho','min_p','cfl_start_dt_bound'])>0
 out=dict(status='PASS',scope='Cold cylinder same-state 23 diagnostic quantities and RHS at 101x61x20; interpolated 51x31x20 positive native grid/state/RHS. Not a convergence or production-accuracy acceptance.',optimized_vs_checked_max_scaled_difference=max(errors.values()),errors=errors,coarse_interpolated_probe=warm,production_solution_accepted=False,optimized_executable_sha256=hashlib.sha256((R/'code/LASTFit_portability_repair/build_optimized_R18/SFSolver.exe').read_bytes()).hexdigest())
 (R/'revision/optimized_build_probe_checks.json').write_text(json.dumps(out,indent=2),encoding='utf8');print(json.dumps({k:v for k,v in out.items() if k not in ['errors','coarse_interpolated_probe']}))
if __name__=='__main__':main()
