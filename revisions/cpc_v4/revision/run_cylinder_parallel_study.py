"""Continue coarse/fine concurrently; the existing published medium is read-only."""
from pathlib import Path
import sys,json,subprocess,os,time,ctypes,datetime
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
from run_cylinder_grid_convergence import D,read,dump,passed
from windows_cpu_topology import physical_core_cpu_lists
NAMES=['A01_cylinder_G1','A03_cylinder_G3']
def memory():
 class M(ctypes.Structure):_fields_=[('length',ctypes.c_ulong),('load',ctypes.c_ulong)]+[(n,ctypes.c_ulonglong) for n in ['total_phys','avail_phys','total_commit','avail_commit','total_virtual','avail_virtual','reserved']]
 m=M();m.length=ctypes.sizeof(m);assert ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
 return {n:int(getattr(m,n)) for n in ['total_phys','avail_phys','total_commit','avail_commit']}
def main():
 assert read(R/'revision/active_solver_build.json')['status']=='PASS'
 topology=physical_core_cpu_lists();cpus=[topology['coarse_cpus'],topology['fine_cpus']]
 assert set(cpus[0]).isdisjoint(cpus[1])
 control=read(D/'control.json');assert not control['pause_after_batch']
 lock=D/'parallel_controller.lock'
 with lock.open('x',encoding='utf8') as f:json.dump(dict(pid=os.getpid(),started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),f)
 handles=[];children={};info={}
 ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
 try:
  for name,pins in zip(NAMES,cpus):
   statepath=D/(name+'_progress.json')
   if statepath.exists() and read(statepath).get('accepted',False):continue
   stdout=(D/(name+'_parallel.stdout.log')).open('w',encoding='utf8');stderr=(D/(name+'_parallel.stderr.log')).open('w',encoding='utf8');handles.extend([stdout,stderr])
   env=os.environ.copy();env['I_MPI_PIN_PROCESSOR_LIST']=','.join(map(str,pins));env['I_MPI_DEBUG']='5'
   p=subprocess.Popen([sys.executable,'-X','utf8','-B','-S',str(R/'revision/run_cylinder_grid_convergence.py'),'--only',name,'--resume','--batch-steps','10'],cwd=R,env=env,stdout=stdout,stderr=stderr,creationflags=subprocess.CREATE_NO_WINDOW)
   children[name]=p;info[name]=dict(controller_pid=p.pid,ranks=4,logical_CPU_pins=pins)
  while True:
   states={name:read(D/(name+'_progress.json')) if (D/(name+'_progress.json')).exists() else dict(status='starting') for name in NAMES}
   exits={n:p.poll() for n,p in children.items()}
   progress=dict(status='parallel_coarse_fine_running',code_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',controllers=info,cases=states,controller_exit_codes=exits,hardware=topology,memory=memory(),retained_medium=read(R/'revision/retained_medium_paper_provenance.json'),medium_new_iterations=0,frequency_frames_fft_modified=False)
   if all(s.get('accepted') and passed(s['final_metrics']) for s in states.values()):
    progress['status']='coarse_fine_accepted_comparison_pending';dump(D/'progress.json',progress);break
   if all(code is not None for code in exits.values()):
    progress['status']='stopped_requires_inspection';dump(D/'progress.json',progress)
    raise RuntimeError('A worker ended without acceptance; original checkpoints are preserved')
   dump(D/'progress.json',progress);time.sleep(5)
  # Each worker writes immutable accepted records before this point. Wait for
  # clean worker completion before invoking postprocessing exactly once.
  for p in children.values():assert p.wait(timeout=60)==0
  for script in ['compare_cylinder_three_grids.py','write_cylinder_grid_paper_update.py']:
   done=subprocess.run([sys.executable,'-X','utf8','-B','-S',str(R/'revision'/script)],cwd=R)
   if done.returncode:raise RuntimeError('Postprocessing requires inspection: '+script)
  progress['status']='coarse_fine_accepted_existing_medium_compared_paper_draft_built';dump(D/'progress.json',progress)
 finally:
  for h in handles:h.close()
  # A failed supervisor never kills independent scientific workers.
  if all(p.poll() is not None for p in children.values()) and lock.exists():lock.unlink()
if __name__=='__main__':main()
