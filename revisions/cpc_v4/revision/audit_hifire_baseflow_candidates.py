"""Read existing native checkpoints only; never invoke a solver or MPI."""
from pathlib import Path
import sys,re,struct,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
def sha(b):return hashlib.sha256(b).hexdigest()
def config(p):
 text=p.read_text(encoding='utf8',errors='replace');out={}
 for line in text.splitlines():
  m=re.match(r'\s*(\w+)\s*=\s*([^,!\s]+)',line.split('!')[0])
  if m:
   try:out[m[1].lower()]=float(m[2].lower().replace('d','e'))
   except ValueError:pass
 return out
def records(p):
 data=p.read_bytes();out=[];pos=0
 while pos<len(data):
  assert pos+8<=len(data),(p,pos);n=struct.unpack_from('<i',data,pos)[0];assert n>=0,(p,n)
  assert pos+8+n<=len(data),(p,n);assert struct.unpack_from('<i',data,pos+4+n)[0]==n,(p,n)
  out.append(memoryview(data)[pos+4:pos+4+n]);pos+=8+n
 return data,out
def inspect(folder,cfg):
 p=Path(folder);params=config(cfg);ff=sorted(p.glob('SF_Results*.flowsfg'));ss=sorted(p.glob('SF_Results*.shksfg'))
 report=dict(path=str(p),config_source=str(cfg),config_sha256=sha(cfg.read_bytes()),grid=[int(params[k]) for k in ['nx','ny','nz']],partition=[int(params[k]) for k in ['npx0','npz0']],files=len(ff),shock_files=len(ss),solver_executed=False,current_operator_baseflow_accepted=False)
 nx,ny,nz=report['grid'];npx,npz=report['partition'];report['ranks_contiguous']=len(ff)==npx*npz and [x.stem for x in ff]==[f'SF_Results{i:05d}' for i in range(npx*npz)]
 checked=[];compatible_ghosts=set(range(0,7));hmin=1e99;vmax=0.;bad=0;qsmin=1e99;psmin=1e99;geom=[np.inf,-np.inf];nodes=0
 for rank,pf in enumerate(ff):
  data,recs=records(pf);sp=pf.with_suffix('.shksfg');sd,srec=records(sp)
  assert len(recs)==4 and len(srec)==2,(pf,len(recs),len(srec))
  assert len(recs[0])==5*len(recs[1]) and all(len(x)==len(recs[1]) for x in recs[1:]),pf
  assert len(srec[0])==len(srec[1]) and len(recs[1])==ny*len(srec[0]),pf
  ix=rank%npx;iz=rank//npx;ni=nx//npx+int(ix<nx%npx);nk=nz//npz+int(iz<nz%npz)
  possible={g for g in range(7) if (ni+2*g)*(nk+2*g)*8==len(srec[0])};compatible_ghosts &= possible
  h=np.frombuffer(srec[0],dtype='<f8');v=np.frombuffer(srec[1],dtype='<f8');hmin=min(hmin,float(np.nanmin(h)));vmax=max(vmax,float(np.nanmax(np.abs(v))))
  if 3 in possible:
   q=np.frombuffer(recs[0],dtype='<f8').reshape((5,ni+6,ny,nk+6),order='F')[:,3:3+ni,:,3:3+nk]
   bad+=int((~np.isfinite(q)).sum());nodes+=int(q[0].size);qsmin=min(qsmin,float(np.nanmin(q[0])))
   pressure=(1.4-1)*(q[4]-np.sum(q[1:4]**2,axis=0)/(2*q[0]));psmin=min(psmin,float(np.nanmin(pressure)))
   x=np.frombuffer(recs[1],dtype='<f8').reshape((ni+6,ny,nk+6),order='F')[3:3+ni,:,3:3+nk];geom=[min(geom[0],float(np.nanmin(x))),max(geom[1],float(np.nanmax(x)))]
  checked.append(dict(rank=rank,flow_sha256=sha(data),shock_sha256=sha(sd),record_bytes=[len(x) for x in recs],ghost_candidates=sorted(possible)))
 report.update(compatible_ghost_widths=sorted(compatible_ghosts),matches_current_ghost3=3 in compatible_ghosts,minimum_shock_height=hmin,max_abs_saved_shock_velocity=vmax,physical_Q_nonfinite=bad if 3 in compatible_ghosts else None,physical_rho_min=qsmin if nodes else None,physical_pressure_min=psmin if nodes else None,x_range=geom if nodes else None,checked=checked)
 return report
def main():
 fine=R/'code/LASTFit_dd59ee8e59a3_baseline/example/hifire5_acoustic/Config_E4_fine.cfg'
 jobs=[('I:/Result/Hifire5b/RESU',Path('I:/Result/Hifire5b/Config.cfg')),('I:/Result/Hifire5b/RESU_new',Path('I:/Result/Hifire5b/Config.cfg')),('I:/Result/Un_Hifire_fine/RESU',fine)]
 out=R/'results/hifire_baseflow_reaudit_20261126';out.mkdir(exist_ok=True)
 result=[]
 for folder,cfg in jobs:
  try:r=inspect(folder,cfg)
  except Exception as e:r=dict(path=folder,error=repr(e),solver_executed=False)
  result.append(r);print(json.dumps({k:v for k,v in r.items() if k!='checked'},ensure_ascii=False),flush=True)
 (out/'native_checkpoint_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
if __name__=='__main__':main()
