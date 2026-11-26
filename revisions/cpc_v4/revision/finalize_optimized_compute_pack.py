from pathlib import Path
import json,sys,shutil
R=Path(__file__).resolve().parents[1];O=R/'Long_Calculation_Cases/Optimized_20261126';P=R/'code/LASTFit_portability_repair'
sys.path.insert(0,str(O/'A01_cylinder_G1/tools'))
from case_tools import edit,sha,config
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 case_rows=[]
 for root in O.iterdir():
  if not (root/'case.json').exists():continue
  p=root/'case.json';m=json.loads(p.read_text(encoding='utf8'));c=root/'Config.cfg';t=c.read_text(encoding='utf8')
  if m['kind']=='hifire_grid':px,pz=(1,2) if root.name.startswith('H01') else (2,2)
  elif m['kind'] in ['hifire_NS','hifire_LNS']:px,pz=1,2
  elif m['kind']=='scaling':px,pz=int(m['ranks']),1
  else:px,pz=2,1
  for k,v in [('npx0',px),('npz0',pz)]:t=edit(t,k,v)
  if m['kind'] in ['hifire_NS','hifire_LNS']:
   import math
   period=2*math.pi/(3700*(1+1/6));steps=2**14;dt=period/steps
   for k,v in [('FixedDeltaTime',dt),('LNS_dt',dt),('TotalTimeSteps',8*steps),('LNS_STEPS_MAX',8*steps),('StepsWriteData',steps//128)]:t=edit(t,k,v)
   m['candidate_steps_per_forcing_period']=steps;m['candidate_window_periods']=8;m['time_control_verified']=False
   m['hard_holds']+=['必须由本基流NS与LNS实际CFL/时间误差和信号到达共同决定步长/窗口；当前只是候选，不能直接解锁。']
  m['ranks']=px*pz
  c.write_text(t,encoding='ascii')
  shutil.copy2(R/'revision/interpolate_native_initial.py',root/'tools/interpolate_native_initial.py')
  shutil.copy2(P/'build_clean/native_grid_template.exe',root/'bin/native_grid_template.exe')
  shutil.copy2(P/'tests/native_grid_template.f90',root/'tools/native_grid_template.f90')
  dump(p,m);dump(root/'files.sha256.json',{x.relative_to(root).as_posix():sha(x) for x in root.rglob('*') if x.is_file() and x.name!='files.sha256.json'})
  case_rows.append(m)
 q=O/'cases_manifest.json';old=json.loads(q.read_text(encoding='utf8'));old.update(cases=case_rows,grid_template_driver_compiled=True,grid_template_executed=False,native_interpolation_synthetic_tests='revision/native_initial_interpolation_tests.json',all_memory_prioritised_for_task=True);dump(q,old)
 print('Case configurations, grid-template executable and exact hashes frozen; no solver launched.')
if __name__=='__main__':main()
