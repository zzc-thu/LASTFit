"""Windows sharing-lock regression: monitoring must survive transient readers."""
from pathlib import Path
import sys,ctypes,threading,time,json,ast
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'revision'))
import run_native_job as runner
from run_cylinder_grid_convergence import dump,read
p=R/'tmp/status_writer_lock_test.json';p.write_text('{}',encoding='utf8')
k=ctypes.windll.kernel32;k.CreateFileW.restype=ctypes.c_void_p;k.CloseHandle.argtypes=[ctypes.c_void_p]
for writer in [runner.dump,dump]:
 handle=k.CreateFileW(str(p),0x80000000,1,None,3,0,None);assert handle not in [0,None,ctypes.c_void_p(-1).value]
 t=threading.Thread(target=lambda:(time.sleep(.35),k.CloseHandle(handle)));t.start();start=time.monotonic();writer(p,dict(status='PASS'));t.join()
 assert read(p)['status']=='PASS' and time.monotonic()-start>=.3
for name in ['run_native_job.py','run_cylinder_grid_convergence.py','compare_cylinder_three_grids.py']:ast.parse((R/'revision'/name).read_text(encoding='utf8'))
report=dict(status='PASS',scope='Native runner and controller atomic status writers recover after an actual transient Windows deny-delete reader; Python syntax checked. No CFD convergence claimed.')
(R/'revision/runtime_status_writer_checks.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(report)
