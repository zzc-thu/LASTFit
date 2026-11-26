"""Small mathematical/format tests; no solver, no research-field alteration."""
from pathlib import Path
import sys,json,tempfile
sys.path.insert(0,str(Path(__file__).resolve().parent))
from interpolate_native_initial import np,interpolate,save,load,pressure
R=Path(__file__).resolve().parents[1]
def field(n,m,k):
 x=np.linspace(0,1,n);eta=np.linspace(0,1,m)**2;th=np.arange(k)*2*np.pi/k
 xyz=np.empty((3,n,m,k));xyz[0]=x[:,None,None];xyz[1]=(1+.2*eta[None,:,None])*np.cos(th)[None,None,:];xyz[2]=(1+.2*eta[None,:,None])*np.sin(th)[None,None,:]
 q=np.zeros((5,n,m,k));q[0]=1+.1*x[:,None,None]+.2*eta[None,:,None];q[4]=5+.3*x[:,None,None]+.4*eta[None,:,None]
 return q,xyz,np.full((n,k),.2),np.zeros((n,k))
def main():
 q,x,h,v=field(9,7,12);expected,target,ht,vt=field(13,11,16)
 try:interpolate(q,x,h,v,target,1e-12)
 except AssertionError:pass
 else:raise AssertionError('Unrealistically tight geometry tolerance should reject coarse circumferential chords')
 out,xx,hh,vv,err=interpolate(q,x,h,v,target,.05)
 assert np.max(np.abs(out-expected))<2e-14
 assert np.max(np.abs(xx-target))<2e-14 and np.max(np.abs(hh-ht))<1e-14
 assert pressure(out,1.4).min()>0
 c=dict(nx=13,ny=11,nz=16,npx0=3,npz0=4)
 temp=R/'tmp/native_interpolation_unit';temp.mkdir(exist_ok=True)
 with tempfile.TemporaryDirectory(dir=temp) as td:
  save(Path(td),c,out,xx,hh,vv);qr,xr,hr,vr,hashes=load(Path(td),c)
  assert np.array_equal(qr,out) and np.array_equal(xr,xx) and np.array_equal(hr,hh) and np.array_equal(vr,vv)
  assert len(hashes)==24
 # Circle registration must not use cumulative polygonal chord length:
 # changing the number of surface nodes would shift every fine wall station.
 def cylinder(n,m,k):
  t=np.linspace(.1,1.4,n);e=np.linspace(0,1,m)**2;z=np.linspace(0,5,k)
  xx=np.empty((3,n,m,k));xx[0]=(1+.2*e[None,:,None])*np.cos(t)[:,None,None];xx[1]=(1+.2*e[None,:,None])*np.sin(t)[:,None,None];xx[2]=z[None,None,:]
  qq=np.zeros((5,n,m,k));qq[0]=1+.1*t[:,None,None]+.2*e[None,:,None];qq[4]=5+.3*t[:,None,None]+.4*e[None,:,None]
  return qq,xx,np.full((n,k),.2),np.zeros((n,k))
 cq,cx,ch,cv=cylinder(7,6,8);expected_c,target_c,_,_=cylinder(25,15,12)
 co,cc,_,_,circle_error=interpolate(cq,cx,ch,cv,target_c,1e-12,model=1)
 assert np.max(np.abs(co-expected_c))<2e-14
 assert np.max(np.abs(cc-target_c))<2e-14 and circle_error<2e-14
 report=dict(status='PASS',tests=['linear wall-x/normal interpolation','constant/positive conservative state','periodic circumferential interpolation','target normal-ray geometry reconstruction','12-rank Fortran-record write/read roundtrip','cylinder circular-angle registration, fine wall stations between coarse nodes'],maximum_Q_error=float(np.max(np.abs(out-expected))),maximum_cylinder_Q_error=float(np.max(np.abs(co-expected_c))),cylinder_wall_registration_error=circle_error,scope='synthetic interpolation and native-format unit tests; not production convergence evidence',solver_executed=False)
 (R/'revision/native_initial_interpolation_tests.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report))
if __name__=='__main__':main()
