"""Affine Cartesian control; preserve the original curved diagnostic driver."""
from pathlib import Path
import hashlib,json
here=Path(__file__).resolve().parent
s=(here/'native_gcl.f90').read_text(encoding='utf-8')
old=' nlen=sqrt(sum(nn**2));un=nn/nlen;dnormal=(dn-un*sum(un*dn))/nlen'
assert s.count(old)==1
s=s.replace(old,''' ! Cartesian control: x=-H*eta, y=r, z=phi; uniform affine metrics.
 wallsx(i,k)=0.d0;wallsxdxi(i,k)=0.d0
 nn=[-1.d0,0.d0,0.d0];dn=0.d0
'''+old)
s=s.replace('heta(i,j,k)=eta0+.06d0/pi0*sin(pi0*eta0)','heta(i,j,k)=eta0')
s=s.replace('hetadeta(i,j,k)=(1.d0+.06d0*cos(pi0*eta0))/(ny-1)','hetadeta(i,j,k)=1.d0/(ny-1)')
s=s.replace('shape0=1.d0+.1d0*cos(2.d0*r0)*cos(2.d0*ph)','shape0=1.d0')
s=s.replace('a2=.02d0*sin(2.d0*r0)*sin(ph)','a2=0.d0')
needle=' call get_command_argument(1,arg);read(arg,*)ModelType'
assert s.count(needle)==1
s=s.replace(needle,needle+'\n if(ModelType/=1)call MPI_Abort(MPI_COMM_WORLD,96,ierr)')
(here/'native_gcl_control.f90').write_text(s,encoding='utf-8')
(here.parent/'affine_control_protocol.json').write_text(json.dumps(dict(control='Cartesian affine mapping, uniform flow, same extracted production split-flux and native derivative/MPI maps',changed_only=['wall curvature and normal','eta grading removed','H spatial variation removed'],production_source_changed=False,original_driver_sha256=hashlib.sha256((here/'native_gcl.f90').read_bytes()).hexdigest(),control_driver_sha256=hashlib.sha256((here/'native_gcl_control.f90').read_bytes()).hexdigest()),indent=2),encoding='utf-8')
print('Prepared affine Cartesian control.')
