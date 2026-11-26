"""Serial warm-start cylinder convergence with independent native RHS acceptance.

Each batch and probe is isolated. Failed jobs preserve the previous checkpoint.
This is a grid-study continuation controller, not a wall-clock speedup benchmark.
"""
from pathlib import Path
import argparse,csv,json,hashlib,subprocess,sys,time,ctypes
R=Path(__file__).resolve().parents[1];O=R/'Long_Calculation_Cases/Optimized_20261126';D=R/'results/cylinder_grid_convergence_20261126';D.mkdir(exist_ok=True)
sys.path.insert(0,str(R/'revision'))
from interpolate_native_initial import cfg,load,np,pressure
EXE=R/'code/LASTFit_portability_repair/build_optimized_R18/SFSolver.exe';PROBE=EXE.with_name('steady_acceptance_probe.exe')
if not EXE.exists():
 EXE=O/'A01_cylinder_G1/bin/SFSolver_optimized.exe';PROBE=EXE.with_name('steady_acceptance_probe.exe')
CONTROL=D/'control.json'
SUMMARY=D/'serial_progress.json'
ACTIVE_BUILD=R/'revision/active_solver_build.json'
if ACTIVE_BUILD.exists():
 _build=json.loads(ACTIVE_BUILD.read_text(encoding='utf8'))
 EXE=R/_build['solver_exe'];PROBE=R/_build['probe_exe']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):
 tmp=p.with_suffix('.json.tmp');tmp.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
 for attempt in range(101):
  try:tmp.replace(p);return
  except PermissionError:
   if attempt==100:raise
   time.sleep(.1)
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def metrics(p):
 with p.open(encoding='utf-8-sig') as f:return {v['quantity']:float(v['value']) for v in csv.DictReader(f)}
def observe(checkpoint,c):
 q,x,h,v,files=load(checkpoint,c);p=pressure(q,c['gamma']);temp=c['gamma']*c['mach_ref']**2*p/q[0]
 n=np.linalg.norm(x-x[:,:,0:1,:],axis=0);grad=np.empty((q.shape[1],q.shape[3]))
 for i in range(q.shape[1]):
  for k in range(q.shape[3]):
   z=n[i,:5,k];scale=z[-1];A=np.stack([(z/scale)**j for j in range(5)])
   rhs=np.zeros(5);rhs[1]=1/scale;weights=np.linalg.solve(A,rhs);grad[i,k]=weights@temp[i,:5,k]
 tw=c['twall'];cs=110.4/c['te_ref'];mu=tw**1.5*(1+cs)/(tw+cs)/c['re_ref'];heat=mu/((c['gamma']-1)*c['mach_ref']**2*c['pr_ref'])*grad
 return dict(p=p[:,0,:],h=h,heat=heat,x=x[:,:,0,:],max_v=float(np.max(np.abs(v)))),files
def delta(a,b):return {k:float(np.max(np.abs(a[k]-b[k]))/max(1.,float(np.max(np.abs(a[k]))))) for k in ['p','h','heat']}
def job(root,name,action,checkpoint,steps,cfl):
 args=[sys.executable,'-X','utf8','-B','-S',str(R/'revision/run_native_job.py'),'--case',str(root),'--name',name,'--exe',str(EXE if action=='solver' else PROBE),'--action',action,'--checkpoint',str(checkpoint),'--max-seconds','3600','--cfl',str(cfl)]
 if action=='solver':args+=['--steps',str(steps)]
 log=D/(root.parent.name+'_'+root.name+'_'+name+'.txt')
 with log.open('w',encoding='utf8') as f:done=subprocess.run(args,cwd=R,stdout=f,stderr=subprocess.STDOUT)
 path=root/'jobs'/name
 return done.returncode,path
def residual(m):return max(m[f'independent_scaled_rhs_{i}'] for i in range(1,6))
def boundary(m):return max(m[f'projection_scaled_change_{i}'] for i in range(1,6))
def passed(m):return residual(m)<=1e-9 and boundary(m)<=1e-11 and m['shock_velocity_max']<=1e-10 and m['shock_acceleration_max']<=1e-10
def verify_probe(m):
 assert all(np.isfinite(v) for v in m.values())
 assert min(m[k] for k in ['min_J','min_rho','min_p','min_H','cfl_start_dt_bound'])>0
def main():
 global SUMMARY
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--only',choices=['A01_cylinder_G1','A03_cylinder_G3']);ap.add_argument('--batch-steps',type=int,default=100);ap.add_argument('--resume',action='store_true');args=ap.parse_args()
 SUMMARY=D/(args.only+'_queue.json') if args.only else D/'serial_progress.json'
 if ACTIVE_BUILD.exists():
  build=read(ACTIVE_BUILD);assert build['status']=='PASS'
  assert sha(EXE)==build['solver_sha256'] and sha(PROBE)==build['probe_sha256']
 else:
  assert read(R/'revision/optimized_build_probe_checks.json')['status']=='PASS'
  assert sha(EXE)==read(R/'revision/optimized_build_probe_checks.json')['optimized_executable_sha256']
  assert read(R/'revision/steady_acceptance_diagnostic_checks.json')['status']=='PASS'
  assert sha(PROBE)==read(R/'revision/steady_acceptance_diagnostic_checks.json')['acceptance_probe_sha256']
 ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
 cases=[args.only] if args.only else ['A01_cylinder_G1','A03_cylinder_G3']
 overall=dict(status='running',priority='cylinder_three_grid_first; cold-start performance postponed',code_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',exe_sha256=sha(EXE),probe_sha256=sha(PROBE),controller_sha256=sha(Path(__file__)),grids=[[51,31,20],[101,61,20],[201,121,20]],source='archived converged 101x61x20 cylinder, interpolated/repartitioned; current operator acceptance required',rhs_scope='independent physical DOFs; raw algebraic-row RHS retained separately',rhs_tolerance=1e-9,boundary_projection_tolerance=1e-11,shock_velocity_tolerance=1e-10,shock_acceleration_tolerance=1e-10,extra_iteration_quantity_tolerance=1e-8,cases={})
 for name in cases:
  root=O/name
  if (root/'active_run_case.json').exists():root=root/read(root/'active_run_case.json')['case_directory']
  statepath=D/(name+'_progress.json');initial=root/'interpolated_initial_01';c=cfg(root/'Config.cfg')
  assert initial.exists(),f'Initial interpolation not prepared: {name}'
  ir=read(initial/'interpolation_report.json');assert ir['target_config_sha256']==sha(root/'Config.cfg') and ir['physical_rho_min']>0 and ir['physical_p_min']>0
  for filename,h in ir['files'].items():assert sha(initial/filename)==h,'Interpolated initial checkpoint changed'
  if statepath.exists():
   assert args.resume,'Progress already exists; use explicit --resume'
   state=read(statepath)
   if state['status']=='accepted':overall['cases'][name]=state;continue
   checkpoint=Path(state['checkpoint']);batch=state['next_batch'];cfl=state['next_cfl']
  else:
   # Reuse the successful small CFL=1 pilot for G1; it started from the interpolation.
   pilot=root/'jobs/optimized_warm_pilot_cfl1_01/RESU'
   checkpoint=pilot if name=='A01_cylinder_G1' and pilot.exists() else initial
   batch=1;cfl=128.;state=dict(status='running',case=name,grid=list(map(int,[c['nx'],c['ny'],c['nz']])),source_interpolation=str(initial),checkpoint=str(checkpoint),next_batch=batch,next_cfl=cfl,history=[],accepted=False)
  state.update(exe_sha256=sha(EXE),probe_sha256=sha(PROBE))
  candidate=None;failure_count=0
  while batch<=10000:
   control=read(CONTROL) if CONTROL.exists() else {}
   case_control=D/('control_'+name+'.json')
   if case_control.exists():control.update(read(case_control))
   if control.get('pause_after_batch',False):
    state.update(status='paused_at_checkpoint',checkpoint=str(checkpoint),next_batch=batch,next_cfl=cfl);dump(statepath,state)
    overall.update(status='paused_at_checkpoint');overall['cases'][name]=state;dump(SUMMARY,overall);return
   steps=int(control.get('batch_steps',args.batch_steps));assert 1<=steps<=500
   max_cfl=float(control.get('max_cfl',8192.));assert 1<=max_cfl<=65536
   cfl=min(cfl,max_cfl)
   state.update(status='running',active_batch=batch,active_cfl=cfl,checkpoint=str(checkpoint),next_batch=batch,next_cfl=cfl)
   dump(statepath,state);overall['cases'][name]=state;dump(SUMMARY,overall)
   label=f'convergence_b{batch:05d}_cfl{cfl:.4g}'
   code,work=job(root,label,'solver',checkpoint,steps,cfl)
   if code!=0:
    from run_native_job import snapshot
    live=snapshot(str(work))
    if live:raise RuntimeError(f'Native child still running after runner error; preserve job and inspect before launching another: {work}')
    info=read(work/'run_record.json') if (work/'run_record.json').exists() else {}
    state['history'].append(dict(batch=batch,cfl=cfl,status='job_failed_not_accepted',job_record_status=info.get('status'),native_exit_code=info.get('exit_code'),run=str(work),previous_checkpoint_preserved=str(checkpoint)))
    failure_count+=1;cfl*=.5;batch+=1
    state.update(next_batch=batch,next_cfl=cfl);dump(statepath,state)
    if failure_count>=5 or cfl<.03:raise RuntimeError(f'{name}: repeated native step failure; inspect preserved evidence')
    continue
   code,probe=job(root,label+'_probe','probe',work/'RESU',0,cfl)
   assert code==0,probe
   m=metrics(probe/'probe_metrics.csv');verify_probe(m)
   norm=residual(m);entry=dict(batch=batch,cfl=cfl,status='continued_not_yet_accepted',run=str(work),probe=str(probe),rhs_scope='independent_physical_DOF',rhs_max=norm,raw_rhs_max=max(m[f'scaled_rhs_{i}'] for i in range(1,6)),boundary_projection_change=boundary(m),shock_velocity=m['shock_velocity_max'],shock_acceleration=m['shock_acceleration_max'],wall_seconds=read(work/'run_record.json')['elapsed_seconds'],native_iterations=read(work/'run_record.json')['native_iterations_completed'],exe_sha256=sha(EXE),probe_sha256=sha(PROBE))
   prior=next((v for v in reversed(state['history']) if v.get('rhs_scope')=='independent_physical_DOF' and v.get('status')!='rejected_residual_growth'),None)
   if prior and norm>max(.1,prior['rhs_max']*5):
    entry.update(status='rejected_residual_growth',previous_checkpoint_preserved=str(checkpoint));state['history'].append(entry)
    failure_count+=1;cfl*=.5;batch+=1;state.update(next_batch=batch,next_cfl=cfl);dump(statepath,state)
    if failure_count>=5:raise RuntimeError('Repeated residual growth; inspect preserved checkpoints')
    continue
   state['history'].append(entry);checkpoint=work/'RESU';batch+=1;failure_count=0
   print(json.dumps(dict(case=name,batch=batch-1,cfl=cfl,rhs_max=norm,shock_v=m['shock_velocity_max'],shock_a=m['shock_acceleration_max'],accepted=False)),flush=True)
   if passed(m):
    obs,files=observe(checkpoint,c)
    if candidate is not None:
     drift=delta(candidate['obs'],obs)
     if max(drift.values())<=1e-8:
      state.update(status='accepted',accepted=True,checkpoint=str(checkpoint),acceptance_probe=str(probe),final_metrics=m,extra_iteration_relative_drift=drift,checkpoint_sha256=files,next_batch=batch,next_cfl=cfl)
      np.savez_compressed(D/(name+'_wall_data.npz'),**obs)
      dump(statepath,state);print(name+' genuine RHS/extra-iteration acceptance PASS',flush=True);break
    candidate=dict(obs=obs,checkpoint=str(checkpoint))
   else:candidate=None
   # Adaptive pseudo-time CFL does not alter the steady operator. Rejecting a
   # solve always restores the previous native checkpoint; failed runs are retained.
   if prior and norm<=prior['rhs_max']*1.05:cfl=min(max_cfl,cfl*1.4)
   state.update(checkpoint=str(checkpoint),next_batch=batch,next_cfl=cfl);dump(statepath,state)
   overall['cases'][name]=state;dump(SUMMARY,overall)
  else:raise RuntimeError('Native convergence not established at controller iteration limit')
  overall['cases'][name]=state;dump(SUMMARY,overall)
 overall['status']='selected_cases_accepted';dump(SUMMARY,overall)
 print('Selected cylinder cases accepted; see progress.json for comparison status.',flush=True)
if __name__=='__main__':
 try:main()
 except Exception as error:
  if (SUMMARY).exists():
   progress=read(SUMMARY);progress.update(status='stopped_requires_inspection',error_type=type(error).__name__,error=str(error),checkpoint_files_preserved=True);dump(SUMMARY,progress)
  raise
