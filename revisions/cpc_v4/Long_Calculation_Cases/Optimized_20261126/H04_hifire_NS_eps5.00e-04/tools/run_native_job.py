"""Run one isolated native job, preserving logs, exact inputs and sampled job memory.
No automatic acceptance or launch of dependent cases. Caller must first satisfy gates.
"""
from pathlib import Path
import argparse,ctypes as ct,ctypes.wintypes as wt,hashlib,json,os,subprocess,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
from interpolate_native_initial import cfg
class ENTRY(ct.Structure):
 _fields_=[('size',wt.DWORD),('usage',wt.DWORD),('pid',wt.DWORD),('heap',ct.c_size_t),('module',wt.DWORD),('threads',wt.DWORD),('parent',wt.DWORD),('priority',ct.c_long),('flags',wt.DWORD),('exe',wt.WCHAR*260)]
class MEM(ct.Structure):
 _fields_=[('cb',wt.DWORD),('faults',wt.DWORD)]+[(n,ct.c_size_t) for n in ['peakws','ws','peakpaged','paged','peaknonpaged','nonpaged','peakpagefile','pagefile','private']]
K=ct.WinDLL('kernel32',use_last_error=True);PS=ct.WinDLL('psapi',use_last_error=True)
K.CreateToolhelp32Snapshot.restype=wt.HANDLE;K.OpenProcess.restype=wt.HANDLE
K.OpenProcess.argtypes=[wt.DWORD,wt.BOOL,wt.DWORD];K.CloseHandle.argtypes=[wt.HANDLE]
K.Process32FirstW.argtypes=[wt.HANDLE,ct.POINTER(ENTRY)];K.Process32NextW.argtypes=[wt.HANDLE,ct.POINTER(ENTRY)]
K.QueryFullProcessImageNameW.argtypes=[wt.HANDLE,wt.DWORD,wt.LPWSTR,ct.POINTER(wt.DWORD)]
PS.GetProcessMemoryInfo.argtypes=[wt.HANDLE,ct.POINTER(MEM),wt.DWORD]
K.SetPriorityClass.argtypes=[wt.HANDLE,wt.DWORD]
def snapshot(prefix):
 snap=K.CreateToolhelp32Snapshot(2,0);pe=ENTRY();pe.size=ct.sizeof(pe);out=[]
 try:
  ok=K.Process32FirstW(snap,ct.byref(pe))
  while ok:
   if pe.exe.lower().endswith('.exe') and ('sfsolver' in pe.exe.lower() or pe.exe.lower() in ['production_probe.exe','steady_acceptance_probe.exe','native_grid_template.exe','native_hifire_grid_light.exe','operator_test.exe']):
    h=K.OpenProcess(0x1410|0x0200,False,pe.pid)
    if h:
     try:
      buf=ct.create_unicode_buffer(32768);n=wt.DWORD(len(buf))
      if K.QueryFullProcessImageNameW(h,0,buf,ct.byref(n)) and buf.value.lower().startswith(prefix.lower()):
       m=MEM();m.cb=ct.sizeof(m)
       if PS.GetProcessMemoryInfo(h,ct.byref(m),ct.sizeof(m)):
        K.SetPriorityClass(h,0x8000)
        out.append(dict(pid=int(pe.pid),parent=int(pe.parent),path=buf.value,working_set=int(m.ws),private_bytes=int(m.private),peak_working_set=int(m.peakws)))
     finally:K.CloseHandle(h)
   ok=K.Process32NextW(snap,ct.byref(pe))
 finally:K.CloseHandle(snap)
 return out
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def edit(text,key,value):
 import re
 text,n=re.subn(r'(?im)(^\s*'+key+r'\s*=\s*)[^,!\r\n]+',lambda m:m[1]+str(value),text);assert n==1,(key,n)
 return text
def dump(p,v):
 tmp=p.with_suffix('.json.tmp');tmp.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
 # Windows readers/antivirus can briefly deny FILE_SHARE_DELETE. A transient
 # status-file sharing violation must not orphan the running native process.
 for attempt in range(101):
  try:tmp.replace(p);return
  except PermissionError:
   if attempt==100:raise
   time.sleep(.1)
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--case',type=Path,required=True);ap.add_argument('--name',required=True);ap.add_argument('--exe',type=Path,required=True);ap.add_argument('--action',choices=['probe','grid','solver'],required=True);ap.add_argument('--steps',type=int,default=0);ap.add_argument('--max-seconds',type=int,default=0);ap.add_argument('--cold',action='store_true');ap.add_argument('--checkpoint',type=Path);ap.add_argument('--cfl',type=float);ap.add_argument('--save-interval',type=int)
 a=ap.parse_args();root=a.case.resolve();out=root/'jobs'/a.name;assert not out.exists();out.mkdir(parents=True)
 for d in ['RESU','RESU_STEADY','INIT','CheckFiles','JACO','GridTemplate','LNSResults','Pert']:(out/d).mkdir()
 text=(root/'Config.cfg').read_text(encoding='utf8')
 if a.cfl is not None:
  assert a.cfl>0
  text=edit(edit(text,'CFL_Start',a.cfl),'CFL_End',a.cfl)
 if a.cold:text=edit(text,'IF_Continue_Calculate',0)
 if a.action in ['probe','grid']:
  for key,value in [('AnalysisType',1),('Select_Kind_Solver',1),('TotalTimeSteps',0),('LNS_STEPS_MAX',0)]:text=edit(text,key,value)
 else:
  assert a.steps>0
  for key,value in [('TotalTimeSteps',a.steps),('StepsWriteData',min(a.steps,500)),('StepsOutputScreen',min(a.steps,50))]:text=edit(text,key,value)
  if a.save_interval is not None:
   assert a.save_interval>0;text=edit(text,'StepsWriteData',a.save_interval)
 if a.checkpoint:
  text=edit(text,'IF_Continue_Calculate',1)
  c=cfg(root/'Config.cfg');ranks=int(c['npx0']*c['npz0'])
  import shutil
  for rank in range(ranks):
   for ext in ['flowsfg','shksfg']:shutil.copy2(a.checkpoint/f'SF_Results{rank:05d}.{ext}',out/'RESU'/f'SF_Results{rank:05d}.{ext}')
  checkpoint_hashes={p.name:sha(p) for p in (out/'RESU').glob('SF_Results*.*sfg')}
 (out/'Config.cfg').write_text(text,encoding='ascii');c=cfg(out/'Config.cfg');ranks=int(c['npx0']*c['npz0'])
 import shutil
 exe=out/a.exe.name;shutil.copy2(a.exe,exe)
 record=dict(status='starting',action=a.action,case=str(root),job=str(out),steps=a.steps,ranks=ranks,cold=a.cold,config_sha256=sha(out/'Config.cfg'),exe_sha256=sha(exe),source_exe=str(a.exe),started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),sample_interval_seconds=2,peak_total_MPI_rank_working_set=0,peak_total_MPI_rank_private_bytes=0,production_acceptance=False)
 if a.checkpoint:record.update(initial_checkpoint=str(a.checkpoint),initial_checkpoint_sha256=checkpoint_hashes)
 dump(out/'run_record.json',record)
 mpi=Path('C:/Program Files (x86)/Intel/oneAPI/mpi/2021.11/bin/mpiexec.exe')
 args=subprocess.list2cmdline([str(mpi),'-localonly','-n',str(ranks),exe.name])
 batch='@echo off\ncall "C:\\Program Files (x86)\\Intel\\oneAPI\\setvars.bat" intel64 vs2022 > environment_setup.log 2>&1\nif errorlevel 1 exit /b %errorlevel%\n'+args+'\nexit /b %errorlevel%\n'
 (out/'launch_native.cmd').write_text(batch,encoding='ascii')
 env=os.environ.copy();env.update(OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',I_MPI_PIN='1',I_MPI_FABRICS='shm')
 cache=Path(__file__).resolve().parents[1]/'tmp/intel_runtime_environment.json'
 direct=cache.exists()
 if direct:env.update(json.loads(cache.read_text(encoding='utf8')))
 samples=[];first=None;start=time.monotonic();timeout=False
 with (out/'stdout.log').open('w',encoding='utf8') as log:
  launch=[str(mpi),'-localonly','-n',str(ranks),exe.name] if direct else ['cmd.exe','/d','/c','launch_native.cmd']
  p=subprocess.Popen(launch,cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
  record['launcher_pid']=p.pid
  while p.poll() is None:
   now=time.monotonic();procs=snapshot(str(out));ws=sum(v['working_set'] for v in procs);pb=sum(v['private_bytes'] for v in procs)
   if procs and first is None:first=now
   samples.append(dict(elapsed=now-start,rank_working_set=ws,rank_private_bytes=pb,processes=procs));record.update(status='running',elapsed_seconds=now-start,first_rank_launch_seconds=(first-start if first else None),peak_total_MPI_rank_working_set=max(record['peak_total_MPI_rank_working_set'],ws),peak_total_MPI_rank_private_bytes=max(record['peak_total_MPI_rank_private_bytes'],pb),last_processes=procs)
   dump(out/'run_record.json',record)
   if a.max_seconds and now-start>a.max_seconds:
    timeout=True
    for v in procs:subprocess.run(['taskkill','/PID',str(v['pid']),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    subprocess.run(['taskkill','/PID',str(p.pid),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL);break
   time.sleep(2)
  try:code=p.wait(timeout=30)
  except subprocess.TimeoutExpired:code=None
 elapsed=time.monotonic()-start;record.update(status='timeout' if timeout else 'finished' if code==0 else 'failed',exit_code=code,elapsed_seconds=elapsed,first_rank_to_end_seconds=(time.monotonic()-first if first else None),finished_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
 if a.action=='solver' and code==0:
  import re
  text=(out/'stdout.log').read_text(encoding='utf8',errors='replace')
  hit=re.search(r'Iteration\s+has\s+Converged\s+at\s+step\s+(\d+)',text,re.I)
  record['native_iterations_completed']=int(hit[1]) if hit else a.steps
  record['native_steady_exit_marker_present']='End Time Loop' in text
  if not record['native_steady_exit_marker_present']:record['status']='failed_missing_native_exit_marker';code=97
 dump(out/'run_record.json',record);dump(out/'memory_samples.json',samples)
 print(json.dumps(record,ensure_ascii=False),flush=True)
 if code!=0 or timeout:raise SystemExit(1)
if __name__=='__main__':main()
