"""Preserve the published medium field; stage two four-rank warm continuations."""
from pathlib import Path
import sys,json,hashlib,re
R=Path(__file__).resolve().parents[1];O=R/'Long_Calculation_Cases/Optimized_20261126'
sys.path.insert(0,str(R/'revision'))
from interpolate_native_initial import cfg,load,save,pressure,np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 for name in ['A01_cylinder_G1','A03_cylinder_G3']:
  base=O/name;out=base/'parallel_np04';assert not out.exists();out.mkdir()
  text=(base/'Config.cfg').read_text(encoding='utf8')
  for key,value in [('npx0',4),('npz0',1)]:
   text,count=re.subn(r'(?im)(^\s*'+key+r'\s*=\s*)[^,!\r\n]+',lambda m:m[1]+str(value),text);assert count==1
  text,count=re.subn(r'(?m)^/\s*$', ' GMRES_Dimension=40,\n GMRES_Restarts=4,\n/',text);assert count==1
  (out/'Config.cfg').write_text(text,encoding='ascii');target=cfg(out/'Config.cfg')
  if name=='A01_cylinder_G1':
   state=json.loads((R/'results/cylinder_grid_convergence_20261126'/f'{name}_progress.json').read_text(encoding='utf8'))
   assert state['status']=='paused_at_checkpoint';source=Path(state['checkpoint']);source_cfg=source.parent/'Config.cfg'
   lineage='published medium -> original coarse interpolation -> saved coarse continuation -> exact repartition; no prior result is overwritten'
  else:source=base/'interpolated_initial_01';source_cfg=base/'Config.cfg';lineage='published medium -> fine interpolation already prepared -> exact repartition'
  old=cfg(source_cfg);q,x,h,v,files=load(source,old);assert all(int(old[k])==int(target[k]) for k in ['nx','ny','nz'])
  initial=out/'interpolated_initial_01';initial.mkdir();save(initial,target,q,x,h,v)
  qr,xr,hr,vr,newfiles=load(initial,target)
  assert all(np.array_equal(a,b) for a,b in zip([q,x,h,v],[qr,xr,hr,vr]))
  report=dict(scope='warm initial guess, not a steady acceptance certificate',source=str(source),source_config_sha256=sha(source_cfg),source_files=files,target_config_sha256=sha(out/'Config.cfg'),physical_rho_min=float(q[0].min()),physical_p_min=float(pressure(q,target['gamma']).min()),method='Exact native-record repartition; physical Q, XYZ, H and V are bitwise identical',physical_values_bitwise_preserved=True,lineage=lineage,source_accepted=False,current_operator_acceptance_required=True,solver_executed=False,files=newfiles)
  dump(initial/'interpolation_report.json',report)
  dump(base/'active_run_case.json',dict(case_directory='parallel_np04',ranks=4,grid=[int(target[k]) for k in ['nx','ny','nz']],parallel_with_other_grid=True,initial_lineage=lineage,GMRES_Dimension=40,GMRES_Restarts=4,relative_linear_tolerance=.1,production_activated=False))
  print(name+': four-rank warm initial staged; physical fields unchanged',flush=True)
 # Existing medium stays completely read-only. Independently match it to the
 # archived field actually used by the paper's thermal plots.
 source=R/'code/LASTFit_dd59ee8e59a3_baseline/example/circular_cylinder'
 c=cfg(source/'Config.cfg');q,x,h,v,files=load(source/'restart',c);k=int(c['nz'])//2-1
 rho=q[0];vel=q[1:4]/rho;p=(c['gamma']-1)*(q[4]-.5*rho*np.sum(vel*vel,axis=0));temp=c['gamma']*c['mach_ref']**2*p/rho
 npz=R/'results/available_restart_audit/circular_cylinder_midspan.npz';a=np.load(npz)
 fields={**{n:x[j,:,:,k] for j,n in enumerate(['X','Y','Z'])},'P':p[:,:,k],'T':temp[:,:,k],'Rho':rho[:,:,k],**{n:vel[j,:,:,k] for j,n in enumerate(['U','V','W'])},'H':h[:,k],'Vshock':v[:,k]}
 errors={n:float(np.max(np.abs(z-a[n]))/max(1.,float(np.max(np.abs(a[n]))))) for n,z in fields.items()};assert max(errors.values())<2e-14,errors
 inventory=json.loads((R/'results/available_restart_audit/restart_inventory_and_shape_checks.json').read_text(encoding='utf8'))[0]
 dump(R/'revision/retained_medium_paper_provenance.json',dict(status='paper_thermal_field_source_verified',field_source=str(source/'restart'),source_config=str(source/'Config.cfg'),grid=[101,61,20],source_files=files,paper_field_sha256=sha(npz),midspan_scaled_errors=errors,thermal_and_heatflux_source_verified=True,pressure_curve_exact_snapshot_verified=False,previous_pressure_curve_comparison=inventory['original_curve_match'],new_medium_iterations=0,user_instructed_preserve_existing_medium=True,current_operator_residual_evidence='Long_Calculation_Cases/Optimized_20261126/A02_cylinder_G2/jobs/existing_medium_readonly_audit_01/probe_metrics.csv',current_operator_convergence_claimed=False))
 dump(R/'revision/cylinder_followup_request.json',dict(compute_cases=['A01_cylinder_G1','A03_cylinder_G3'],concurrent=True,ranks_each=4,medium='retain existing published thermal field; no new medium time integration',after_coarse_fine_acceptance=['compare physical wall pressure, heat flux, shock H','update manuscript and Chinese pointwise replies with actual values','redline inserted and replaced words; preserve unchanged original words','compile and visually inspect PDFs','synchronize source and cases to Git'],historical_frequency_frames_fft_modified=False))
 print('Git medium is verified as paper thermal/heatflux source; historical pressure curve is separately identified.',flush=True)
if __name__=='__main__':main()
