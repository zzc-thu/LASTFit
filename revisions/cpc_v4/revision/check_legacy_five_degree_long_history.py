"""Inspect recovered historical 5-degree snapshots and their recorded drift."""
from pathlib import Path
import sys,json,re,hashlib,csv,shutil
R=Path(__file__).resolve().parents[1];sys.path[:0]=['F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages',str(R/'revision')]
from search_five_degree_cone_results import reader,params,measure
import numpy as np
S=Path('E:/code/SF_3D/SF_singular_799_first/SF_3D')
O=R/'results/five_degree_deep_search/legacy_5deg_100x151x40';O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name,d):(O/name).write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')

def readwall(f):
 whole,pieces=reader.parse_pvts(f);ni=whole[1]-whole[0]+1;nk=whole[5]-whole[4]+1
 wall=np.zeros((ni,nk,7));counts=np.zeros((ni,nk),int);files=[];eos=[]
 for piece in pieces:
  p=f.parent/piece['source'];e,a=reader.read_vts_piece(p,['P','T','Rho','U'])
  ii=slice(e[0]-whole[0],e[1]-whole[0]+1);kk=slice(e[4]-whole[4],e[5]-whole[4]+1)
  v=np.stack([a[n][:,0,:] for n in ['X','Y','Z','P','T','Rho','U']],axis=-1)
  wall[ii,kk]+=v;counts[ii,kk]+=1
  val=(a['Rho'][1:-1,1:-1,1:-1]*a['T'][1:-1,1:-1,1:-1]/a['P'][1:-1,1:-1,1:-1]).ravel()
  val=val[np.isfinite(val)&(val>0)];eos.append(float(np.median(val)))
  files.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size))
 assert np.all(counts>0);wall/=counts[:,:,None]
 return whole,wall,files,eos

def main():
 cfg=params(S/'Config.cfg');assert cfg['theta_p_deg']==5 and cfg['mach_ref']==6 and cfg['aoa_deg']==1
 factor=cfg['gamma']*cfg['mach_ref']**2
 fields={};records=[];allcurves={}
 for number in [0,15,16,17]:
  f=S/'RESU'/f'Result_{number:08}.pvts'
  if not f.exists():continue
  whole,wall,files,eos=readwall(f);curves={}
  for name,k in [('leeward',0),('windward',20)]:
   x=wall[1:,k,0];angle=np.deg2rad(5);xt=1-np.sin(angle);st=np.pi/2-angle
   s=np.where(x<=xt,np.arccos(np.clip(1-x,-1,1)),st+(x-xt)/np.cos(angle))
   p=factor*wall[1:,k,3];curves[name]=np.column_stack([s,p])
   np.savetxt(O/f'snapshot_{number:02}_{name}.csv',curves[name],delimiter=',',header='s_over_rn,pw_over_pinf',comments='')
  fields[number]=wall;allcurves[number]=curves
  records.append(dict(snapshot=number,index=str(f),index_sha256=sha(f),whole_extent=whole,
   source_files=files,eos_rhoT_over_P_by_piece=eos,wall_temperature_range=[float(wall[1:,:,4].min()),float(wall[1:,:,4].max())]))
  print('Extracted legacy snapshot',number,'nose',curves['leeward'][0,1],flush=True)
 current=allcurves[17];eval_s=np.arange(.05,3.051,.05);metrics={};ref={};present={}
 for name in ['leeward','windward']:
  rr=np.loadtxt(R/'results/cone_reference_correspondence'/f'Li2008_{name}_fullrange.csv',delimiter=',',skiprows=1)[:,:2];ref[name]=rr
  a=np.interp(eval_s,*current[name].T);b=np.interp(eval_s,*rr.T);present[name]=a;e=a-b
  metrics[name]=dict(MAE=float(np.mean(abs(e))),RMS=float(np.sqrt(np.mean(e*e))),range_relative_RMS_percent=float(100*np.sqrt(np.mean(e*e))/np.ptp(b)),max_abs_difference=float(max(abs(e))))
 ds=current['windward'][:,1]-current['leeward'][:,1];ss=current['leeward'][:,0]
 ref_s=np.linspace(max(r[0,0] for r in ref.values()),min(r[-1,0] for r in ref.values()),500)
 ref_d=np.interp(ref_s,*ref['windward'].T)-np.interp(ref_s,*ref['leeward'].T)
 peaks=dict(candidate=dict(value=float(ds.max()),s_over_rn=float(ss[np.argmax(ds)])),reference=dict(value=float(ref_d.max()),s_over_rn=float(ref_s[np.argmax(ref_d)])))
 errors=np.interp(eval_s,ss,ds)-(np.interp(eval_s,*ref['windward'].T)-np.interp(eval_s,*ref['leeward'].T))
 metrics['asymmetry']=dict(MAE=float(np.mean(abs(errors))),RMS=float(np.sqrt(np.mean(errors**2))),max_abs_difference=float(np.max(abs(errors))))
 drift={}
 for old in [15,16]:
  a=allcurves[old];entry={}
  for name in ['leeward','windward']:
   assert np.array_equal(a[name][:,0],current[name][:,0])
   e=current[name][:,1]-a[name][:,1];mask=ss<=3.55
   entry[name]=dict(max_pressure_change_full_domain=float(np.max(abs(e))),max_pressure_change_reference_window=float(np.max(abs(e[mask]))),relative_to_pressure_max_percent=float(100*np.max(abs(e[mask]))/max(current[name][:,1])))
  delta_old=a['windward'][:,1]-a['leeward'][:,1];entry['asymmetry_change_max_reference_window']=float(np.max(abs((ds-delta_old)[ss<=3.55])))
  drift[str(old)+'_to_17']=entry
 history=[]
 for line in (S/'output.log').read_text(encoding='utf8',errors='replace').splitlines():
  vals=line.split()
  if len(vals)==5 and vals[0].isdigit():
   try:history.append([int(vals[0])]+[float(x.replace('D','E')) for x in vals[1:]])
   except ValueError:pass
 history=np.array(history);np.savetxt(O/'recorded_residual_history.csv',history,delimiter=',',header='iteration,rho_res,rhoE_res,shockH_res,shockV_res',comments='')
 res_summary=dict(first=history[0].tolist(),last=history[-1].tolist(),tail_85000=history[np.argmin(abs(history[:,0]-85000))].tolist(),recorded_stop='mpiexec Ctrl-C appears in archived log, no completed acceptance marker',
  snapshot_step_mapping='Output counter increments on writes; configuration interval is 5000, consistent with snapshot17 near85000. Exact restart/output-counter provenance not asserted as an acceptance certificate.')
 geometry=measure(S/'RESU/Result_00000017.pvts')
 report=dict(status='NEW_MATCHED_GEOMETRY_HISTORICAL_RESULT_RECOVERED_AWAITING_ASSESSMENT',source_directory=str(S),configuration=cfg,
  geometry=geometry,snapshots=records,metrics=metrics,peaks=peaks,wall_pressure_drift=drift,residual_history=res_summary,
  actual_runnable_code_baseline_changed=False,solver_executed=False,production_runs_launched=False,
  limitation='Historical snapshot with recorded iteration history; not acceptance of the repaired dd59 operator and not proof of complete spatial/temporal convergence.')
 dump('analysis.json',report)
 np.savez_compressed(O/'plot_data.npz',wall=fields[17],native_s=ss,native_difference=ds,reference_s=ref_s,reference_difference=ref_d,
  leeward=current['leeward'],windward=current['windward'],reference_leeward=ref['leeward'],reference_windward=ref['windward'])
 for name in ['Config.cfg','output.log','residuals.txt','residuals0.txt','residuals1.txt','OutputResults.f90','main.f90']:
  p=S/name
  if p.exists():shutil.copy2(p,O/name)
 print(json.dumps(dict(metrics=metrics,peaks=peaks,drift=drift,residuals=res_summary),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
