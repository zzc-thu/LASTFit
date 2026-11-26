"""Read-only local/Git inventory and geometry measurement; never launch a solver."""
from pathlib import Path
import os,sys,re,json,subprocess,importlib.util,hashlib,time
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
helper=Path('F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/source_helpers/make_hifire_normal_profiles.py')
spec=importlib.util.spec_from_file_location('reader',helper);reader=importlib.util.module_from_spec(spec);spec.loader.exec_module(reader)
O=R/'results/five_degree_cone_search';O.mkdir(exist_ok=True)
repo=Path('F:/article/博士/cpc/LASTFit')
def dump(name,data):(O/name).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf8')
def git(*args):
 p=subprocess.run(['git','-C',str(repo),*args],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
 if p.returncode:raise RuntimeError(p.stderr.decode('utf8',errors='replace')[:500])
 return p.stdout
def params(p):
 text=p.read_text(encoding='utf8',errors='replace')
 lines='\n'.join(x.split('!')[0] for x in text.splitlines())
 vals={key.lower():float(value.replace('D','E').replace('d','e')) for key,value in re.findall(r'^\s*(\w+)\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][+-]?\d+)?)',lines,re.M)}
 return {k:v for k,v in vals.items() if k in ['modeltype','mach_ref','theta_p_deg','aoa_deg','nx','ny','nz','re_ref','te_ref','twall','gamma','pr_ref','analysistype']}
def inventory():
 roots=[Path(x) for x in ['F:/3D_SF','F:/其他/vadition case/sinM6A1','F:/article/博士/cpc','E:/LastFit2/example','I:/Result','I:/1104','I:/1105','I:/1106'] if Path(x).exists()]
 skip={'.git','.venv','node_modules','python_packages','__pycache__','cpc_v4','cpc_v3_work_materials_20261011','packages','site-packages','.cache','x64','x86','.vs','figure','figures','figures_new','tmp','history'}
 configs=[];pvts=[];errors=[];counts=[]
 for root in roots:
  nd=0;nf=0
  for folder,dirs,files in os.walk(root,followlinks=False,onerror=lambda e:errors.append(str(e))):
   dirs[:]=[x for x in dirs if x.lower() not in skip and not Path(folder,x).is_symlink() and not Path(folder,x).is_junction()]
   nd+=1;nf+=len(files)
   for name in files:
    if name.lower() in ['config.cfg','config_steady.cfg']:
     path=Path(folder,name)
     try:
      values=params(path)
      if values.get('modeltype')==2 and abs(values.get('mach_ref',0)-6)<.05 and abs(values.get('aoa_deg',0)-1)<.05:
       configs.append(dict(path=str(path),parameters=values))
     except (OSError,ValueError) as e:errors.append(str(e))
   outputs=[x for x in files if re.fullmatch(r'Result_\d+\.pvts',x,re.I)]
   if outputs:
    latest=max(outputs,key=lambda x:int(re.search(r'\d+',x)[0]));pvts.append(dict(path=str(Path(folder,latest)),snapshots_in_directory=len(outputs),kind='field'))
   grids=[x for x in files if x.lower() in ['initial_grid.pvts','initialgrid.pvts']]
   for name in grids:pvts.append(dict(path=str(Path(folder,name)),snapshots_in_directory=1,kind='grid'))
  counts.append(dict(root=str(root),directories=nd,files=nf));print('Indexed',root,nd,'directories',len(configs),'matching configs',len(pvts),'field/grid directories',flush=True)
  dump('local_inventory_partial.json',dict(completed_roots=counts,matching_configurations=configs,latest_fields_and_grids=pvts,errors=errors))
 # Include the frozen code baseline as a separately identified copy, without
 # traversing the many historical v4 repairs and prepared case duplicates.
 for p in (R/'code/LASTFit_dd59ee8e59a3_baseline/example/blunt_cone_aoa1').rglob('*.pvts'):
  pvts.append(dict(path=str(p),snapshots_in_directory=1,kind='grid' if 'grid' in p.name.lower() else 'field'))
 result=dict(roots=[str(x) for x in roots],root_counts=counts,matching_configurations=configs,latest_fields_and_grids=pvts,errors=errors,solver_executed=False)
 dump('local_inventory.json',result)
 return result

def measure(path):
 whole,pieces=reader.parse_pvts(path)
 assert pieces,'No readable pieces'
 ni=whole[1]-whole[0]+1;nk=whole[5]-whole[4]+1
 # Assemble only the wall and meridian pressures, never change any field.
 xyz=np.zeros((ni,nk,3));pressure=np.zeros((ni,nk));count=np.zeros((ni,nk),int)
 records=[]
 for piece in pieces:
  p=path.parent/piece['source']
  extent,arrays=reader.read_vts_piece(p,[])
  if not extent[2]<=whole[2]<=extent[3]:continue
  j=whole[2]-extent[2];ii=slice(extent[0]-whole[0],extent[1]-whole[0]+1);kk=slice(extent[4]-whole[4],extent[5]-whole[4]+1)
  wall=np.stack([arrays[n][:,j,:] for n in ['X','Y','Z']],axis=-1)
  xyz[ii,kk]+=wall;count[ii,kk]+=1
  records.append(dict(file=str(p),bytes=p.stat().st_size))
 assert np.all(count>0),'Incomplete wall coverage'
 xyz/=count[:,:,None]
 fits=[]
 for k in sorted(set([0,min(1,nk-1),nk//2,min(nk//2+1,nk-1)])):
  x=xyz[1:,k,0];rad=np.linalg.norm(xyz[1:,k,1:],axis=1)
  valid=(x>np.quantile(x,.65))
  if np.ptp(x[valid])<1e-6:continue
  slope,intercept=np.polyfit(x[valid],rad[valid],1)
  residual=float(np.max(abs(rad[valid]-slope*x[valid]-intercept)))
  fits.append(dict(k=k,half_angle_deg=float(np.rad2deg(np.arctan(slope))),max_radial_fit_error=residual,x_range=[float(x.min()),float(x.max())]))
 assert fits,'Cannot fit cone wall'
 angle=float(np.median([x['half_angle_deg'] for x in fits]));resid=max(x['max_radial_fit_error'] for x in fits)
 return dict(whole_extent=whole,pieces=len(pieces),piece_files=records,wall_geometry_fits=fits,measured_half_angle_deg=angle,cone_fit_residual=resid,
  geometry_matches_5deg=abs(angle-5)<1e-3 and resid<1e-4)

def geometry(inv):
 configs=inv['matching_configurations'];rows=[]
 for candidate in inv['latest_fields_and_grids']:
  p=Path(candidate['path']);low=str(p).lower()
  related=[]
  for c in configs:
   directory=Path(c['path']).parent
   try:p.relative_to(directory);related.append(c)
   except ValueError:pass
  if not related and not any(x in low for x in ['cone','sinm6a1','singular','m6a1']):continue
  entry=dict(**candidate,related_configurations=related)
  try:entry.update(measure(p));entry['status']='GEOMETRY_MEASURED'
  except Exception as e:entry.update(status='UNREADABLE_WITH_CURRENT_READER',error=str(e)[:400])
  rows.append(entry)
  dump('geometry_candidates.json',rows)
  print('Measured',p,entry.get('measured_half_angle_deg',entry.get('error')),flush=True)
 return rows

def git_audit():
 remote=git('ls-remote','--heads','--tags','origin').decode().splitlines()
 revs=git('rev-list','--all').decode().splitlines()
 commits=git('log','--all','--format=%H %ad %s','--date=iso','--','example/blunt_cone_aoa1').decode().splitlines()
 # Find distinct tracked field and grid snapshots across every locally available
 # commit, including the configured dd59 baseline; no checkout/fetch mutation.
 unique={};trees=[]
 for rev in revs:
  entries=git('ls-tree','-r',rev,'--','example/blunt_cone_aoa1').decode().splitlines()
  tree={line.split('\t',1)[1]:line.split('\t',1)[0].split()[2] for line in entries}
  for line in entries:
   meta,path=line.split('\t',1);mode,kind,oid=meta.split()
   if path.lower().endswith('.pvts'):
    dependencies={p:blob for p,blob in tree.items() if Path(p).parent==Path(path).parent and p.lower().endswith('.vts')}
    fingerprint=hashlib.sha256(json.dumps(dependencies,sort_keys=True).encode()).hexdigest()
    unique.setdefault((path,oid,fingerprint),[]).append(rev)
 result=dict(repo=str(repo),remote_refs=remote,local_revision_count=len(revs),cone_history=commits,
  distinct_pvts_objects=[dict(path=path,object_id=oid,vts_dependency_fingerprint=fingerprint,commits=revs) for (path,oid,fingerprint),revs in unique.items()],
  baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',git_mutation=False,solver_executed=False)
 # Extract complete tracked snapshot inputs into the v4 audit folder, preserving
 # the original source repository and avoiding running code from other commits.
 snapshots=[]
 for n,((path,oid,fingerprint),commits) in enumerate(unique.items()):
  rev=commits[0];folder=O/'git_snapshots'/f'{n:02}_{rev[:12]}'
  index=folder/Path(path).name;folder.mkdir(parents=True,exist_ok=True)
  data=git('cat-file','blob',oid);index.write_bytes(data)
  _,pieces=reader.parse_pvts(index)
  for piece in pieces:
   wanted=(Path(path).parent/piece['source']).as_posix()
   target=folder/piece['source'];target.parent.mkdir(parents=True,exist_ok=True)
   try:target.write_bytes(git('show',rev+':'+wanted))
   except Exception as e:result.setdefault('extraction_errors',[]).append(str(e))
  entry=dict(path=path,object_id=oid,vts_dependency_fingerprint=fingerprint,commit=rev,also_in_commits=commits,extracted=str(index.relative_to(R)))
  try:entry.update(measure(index));entry['status']='GEOMETRY_MEASURED'
  except Exception as e:entry.update(status='UNREADABLE_WITH_CURRENT_READER',error=str(e)[:300])
  snapshots.append(entry);print('Git snapshot',rev[:12],path,entry.get('measured_half_angle_deg',entry.get('error')),flush=True)
 result['measured_git_snapshots']=snapshots;dump('git_audit.json',result)
 return result

if __name__=='__main__':
 inv=inventory();rows=geometry(inv);g=git_audit()
 five=[r for r in rows if r.get('geometry_matches_5deg') and r['kind']=='field']
 fivegit=[r for r in g['measured_git_snapshots'] if r.get('geometry_matches_5deg') and 'output/' in r['path']]
 dump('search_summary.json',dict(status='READ_ONLY_SEARCH_COMPLETE',matching_configs=len(inv['matching_configurations']),local_candidates_measured=len(rows),five_degree_local_field_candidates=five,five_degree_git_field_candidates=fivegit,source_code_modified=False,solver_executed=False,production_runs_launched=False))
 print('READ_ONLY_SEARCH_COMPLETE; five-degree field candidates:',len(five),len(fivegit),flush=True)
