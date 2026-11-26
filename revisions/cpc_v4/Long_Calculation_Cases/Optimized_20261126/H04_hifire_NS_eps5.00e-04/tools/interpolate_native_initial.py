"""Body-fitted native restart interpolation for INITIAL GUESSES, not new results.

Reads four-record flow and two-record shock files, gathers physical nodes, then
interpolates in periodic circumferential index, wall x and normalized normal
distance. The target template must come from the same geometry's grid generator.
Rebuilds coordinates using the target wall/normal distribution and interpolated H.
Never advances a solver; never overwrites source/target templates or existing output.
"""
from pathlib import Path
import argparse,hashlib,json,re,struct,sys
try:import numpy as np
except ImportError:
 sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
 import numpy as np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def cfg(p):
 text='\n'.join(s.split('!')[0] for s in Path(p).read_text(encoding='utf-8-sig').splitlines())
 return {k.lower():float(v.lower().replace('d','e')) for k,v in re.findall(r'(?im)^\s*(\w+)\s*=\s*([-+\d.eEdD]+)',text)}
def records(p):
 data=p.read_bytes();out=[];pos=0
 while pos<len(data):
  n=struct.unpack_from('<i',data,pos)[0];assert 0<=n<=len(data)-pos-8,p
  assert struct.unpack_from('<i',data,pos+n+4)[0]==n,p
  out.append(np.frombuffer(data,dtype='<f8',count=n//8,offset=pos+4));pos+=n+8
 assert pos==len(data),p
 return out
def write_records(p,arrays):
 with p.open('xb') as f:
  for a in arrays:
   b=np.asarray(a,dtype='<f8').tobytes(order='F');mark=struct.pack('<i',len(b));f.write(mark);f.write(b);f.write(mark)
def dims(c):return tuple(int(c[k]) for k in ['nx','ny','nz'])
def blocks(c):
 nx,ny,nz=dims(c);px=int(c['npx0']);pz=int(c['npz0']);io=0
 for iz in range(pz):
  nk=nz//pz+(iz<nz%pz);ko=nz//pz*iz+min(iz,nz%pz)
  for ix in range(px):
   ni=nx//px+(ix<nx%px);io=nx//px*ix+min(ix,nx%px)
   yield iz*px+ix,io,ko,ni,nk
def load(root,c):
 nx,ny,nz=dims(c);q=np.empty((5,nx,ny,nz));xyz=np.empty((3,nx,ny,nz));h=np.empty((nx,nz));v=h.copy();hashes={}
 for rank,io,ko,ni,nk in blocks(c):
  pf=root/f'SF_Results{rank:05d}.flowsfg';ps=pf.with_suffix('.shksfg');rr=records(pf);ss=records(ps)
  shape=(ni+6,ny,nk+6);assert len(rr)==4 and len(ss)==2
  q[:,io:io+ni,:,ko:ko+nk]=rr[0].reshape((5,*shape),order='F')[:,3:3+ni,:,3:3+nk]
  for j in range(3):xyz[j,io:io+ni,:,ko:ko+nk]=rr[j+1].reshape(shape,order='F')[3:3+ni,:,3:3+nk]
  h[io:io+ni,ko:ko+nk]=ss[0].reshape((ni+6,nk+6),order='F')[3:3+ni,3:3+nk]
  v[io:io+ni,ko:ko+nk]=ss[1].reshape((ni+6,nk+6),order='F')[3:3+ni,3:3+nk]
  hashes[pf.name]=sha(pf);hashes[ps.name]=sha(ps)
 assert np.isfinite(xyz).all() and np.isfinite(q).all() and np.isfinite(h).all() and np.min(h)>0
 return q,xyz,h,v,hashes
def normal_fraction(xyz):
 dist=np.linalg.norm(xyz-xyz[:,:,0:1,:],axis=0);assert np.min(dist[:,-1,:])>0
 eta=dist/dist[:,-1:,:];assert np.min(np.diff(eta,axis=1))>0
 return eta
def pressure(q,gamma):return (gamma-1)*(q[4]-np.sum(q[1:4]**2,axis=0)/(2*q[0]))
def interpolate(q,x,h,v,target,wall_tol,model=4):
 ns,ny,nz=q.shape[1:];nt,mt,kt=target.shape[1:];es=normal_fraction(x);et=normal_fraction(target)
 out=np.empty((5,nt,mt,kt));ho=np.empty((nt,kt));vo=ho.copy();wall_error=0.
 for k in range(kt):
  z=k*(nz-1)/(kt-1) if model==1 else k*nz/kt
  k0=int(z)%nz;k1=(min(k0+1,nz-1) if model==1 else (k0+1)%nz);b=z-int(z)
  blend=lambda a:(1-b)*a[...,k0]+b*a[...,k1]
  xs=blend(x[:, :,0,:]);ys=blend(q);hs=blend(h);vs=blend(v);ee=blend(es)
  if model==1:
   # The cylinder's analytic angle avoids resolution-dependent polygonal
   # arc-length bias; do not align normalized cumulative chord lengths.
   mat=np.column_stack([2*xs[0],2*xs[1],np.ones(ns)])
   cx,cy,cc=np.linalg.lstsq(mat,xs[0]**2+xs[1]**2,rcond=None)[0]
   radius=np.sqrt(cc+cx**2+cy**2)
   assert np.max(np.abs(np.hypot(xs[0]-cx,xs[1]-cy)-radius))<=wall_tol,'ModelType=1 route requires a circular cylinder'
   source_axis=np.unwrap(np.arctan2(xs[1]-cy,xs[0]-cx))
   circle_angles=np.unwrap(np.arctan2(target[1,:,0,k]-cy,target[0,:,0,k]-cx))
   target_axis=circle_angles.copy()
   target_axis+=2*np.pi*round((np.mean(source_axis)-np.mean(target_axis))/(2*np.pi))
   if source_axis[-1]<source_axis[0]:source_axis=-source_axis;target_axis=-target_axis
  else:source_axis=xs[0];target_axis=target[0,:,0,k]
  assert np.all(np.diff(source_axis)>0),'Surface parameter must be strictly increasing'
  for i in range(nt):
   xt=float(target_axis[i]);assert source_axis[0]-wall_tol<=xt<=source_axis[-1]+wall_tol,'Target beyond source wall range'
   j=int(np.clip(np.searchsorted(source_axis,xt)-1,0,ns-2));a=float(np.clip((xt-source_axis[j])/(source_axis[j+1]-source_axis[j]),0,1))
   sourcewall=(1-a)*xs[:,j]+a*xs[:,j+1]
   if model==1:
    # Compare analytic cylinder surfaces; a linear chord through coarse wall
    # samples is not the physical cylinder and has an O(dtheta^2) sagitta.
    sourcewall[0]=cx+radius*np.cos(circle_angles[i]);sourcewall[1]=cy+radius*np.sin(circle_angles[i])
   wall_error=max(wall_error,float(np.linalg.norm(sourcewall-target[:,i,0,k])))
   assert wall_error<=wall_tol,('Geometry/meridian registration exceeds explicit wall tolerance',i,k,wall_error,wall_tol,sourcewall.tolist(),target[:,i,0,k].tolist())
   e=(1-a)*ee[j]+a*ee[j+1];values=(1-a)*ys[:,j]+a*ys[:,j+1]
   for component in range(5):out[component,i,:,k]=np.interp(et[i,:,k],e,values[component])
   ho[i,k]=(1-a)*hs[j]+a*hs[j+1];vo[i,k]=(1-a)*vs[j]+a*vs[j+1]
 wall=target[:,:,0:1,:];ray=target[:,:,-1:,:]-wall;ray/=np.linalg.norm(ray,axis=0,keepdims=True)
 xo=wall+ray*(et*ho[:,None,:])[None,...]
 return out,xo,ho,vo,wall_error
def save(root,c,q,x,h,v):
 nx,ny,nz=dims(c);assert nz%2==0
 for rank,io,ko,ni,nk in blocks(c):
  ii=np.arange(io-3,io+ni+3);kk=np.arange(ko-3,ko+nk+3)
  singular=int(c.get('modeltype',4))!=1
  ig=np.clip(np.where((ii<0)&singular,-ii-1,ii),0,nx-1);kg=(kk[None,:]+np.where((ii[:,None]<0)&singular,nz//2,0))%nz
  # Cartesian conservative components use the same scalar half-turn map.
  qq=np.stack([q[j,ig[:,None],:,kg].transpose(0,2,1) for j in range(5)])
  xx=[x[j,ig[:,None],:,kg].transpose(0,2,1) for j in range(3)]
  hh=h[ig[:,None],kg];vv=v[ig[:,None],kg]
  write_records(root/f'SF_Results{rank:05d}.flowsfg',[qq,*xx]);write_records(root/f'SF_Results{rank:05d}.shksfg',[hh,vv])
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 for key in ['source','source-config','template','target-config','output']:ap.add_argument('--'+key,type=Path,required=True)
 ap.add_argument('--wall-tolerance',type=float,required=True);ap.add_argument('--geometry-reviewed',action='store_true');ap.add_argument('--allow-unaccepted-seed',action='store_true');ap.add_argument('--accepted-source',type=Path)
 a=ap.parse_args();assert a.geometry_reviewed,'Review geometry, axis orientation and periodic origin first'
 assert a.wall_tolerance>0 and not a.output.exists();sc=cfg(a.source_config);tc=cfg(a.target_config)
 for k in ['mach_ref','gamma','re_ref','te_ref','pr_ref','twall','r_head','lmodel','theta_p_deg','aoa_deg','lz_start','lz_end','geometry_type']:
  assert sc[k]==tc[k],('Physical settings differ',k)
 assert int(tc['modeltype']) in [1,4],'Prepared routes are ModelType=1 cylinder and ModelType=4 HIFiRE'
 q,x,h,v,hh=load(a.source,sc);_,xt,_,_,th=load(a.template,tc)
 accepted=False
 if a.accepted_source:
  ac=json.loads(a.accepted_source.read_text(encoding='utf-8-sig'));assert ac['status']=='accepted' and ac['production_flow_evidence_reviewed'] is True and ac['config_sha256']==sha(a.source_config)
  for name,value in hh.items():assert ac['checkpoint_sha256']['RESU/'+name]==value
  accepted=True
 else:assert a.allow_unaccepted_seed,'Supply real acceptance evidence or explicitly use an unaccepted archived initial guess'
 qo,xo,ho,vo,err=interpolate(q,x,h,v,xt,a.wall_tolerance,int(tc['modeltype']));pp=pressure(qo,tc['gamma'])
 assert np.isfinite(qo).all() and np.isfinite(xo).all() and np.isfinite(vo).all() and np.min(qo[0])>0 and np.min(pp)>0
 a.output.mkdir(parents=True);save(a.output,tc,qo,xo,ho,vo)
 evidence=dict(scope='interpolated initial guess only; no convergence or current-operator acceptance implied',source=str(a.source),source_config_sha256=sha(a.source_config),source_files=hh,target_config_sha256=sha(a.target_config),target_template_files=th,source_accepted=accepted,physical_rho_min=float(qo[0].min()),physical_p_min=float(pp.min()),maximum_wall_registration_error=err,wall_tolerance=a.wall_tolerance,method=('piecewise linear circle-angle/span-coordinate/normalized-wall-normal' if int(tc['modeltype'])==1 else 'piecewise linear wall-x/periodic-circumference/normalized-wall-normal')+' interpolation of conservative state and shock H/V; target normal rays reconstructed',interpolation_script_sha256=sha(Path(__file__)),integral_conservation_claimed=False,current_operator_acceptance_required=True,solver_executed=False,files={p.name:sha(p) for p in a.output.glob('SF_Results*.*sfg')})
 (a.output/'interpolation_report.json').write_text(json.dumps(evidence,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps({k:v for k,v in evidence.items() if k not in ['source_files','target_template_files','files']},ensure_ascii=False))
if __name__=='__main__':main()
