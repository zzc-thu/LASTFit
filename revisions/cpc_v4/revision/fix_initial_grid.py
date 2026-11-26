"""Apply only after the in-flight Taylor suite has closed its source hashes."""
from pathlib import Path
import re
R=Path(__file__).resolve().parents[1];S=R/'code/LASTFit_implicit_repair/src'
p=S/'Initial_Grid.f90';s=p.read_text(encoding='latin-1')
assert s==(R/'code/LASTFit_gcl_repair/src/Initial_Grid.f90').read_text(encoding='latin-1')
s=s.replace('  REAL( kind = rk )::sxi(1:Nx_head_hf)\n','')
s=s.replace('  sxi          =  0.0_rk;\n','')
a=s.index('  xi_ax      = ximax * xim');b=s.index('  !% the first part',a)
s=s[:a]+'''  ! One signed global parameter prevents the old half-array overrun for
  ! both odd and even head counts and preserves both physical endpoints.
  call sf_symmetric_head(sxi_total,Nx_head,xim,ximax)

'''+s[b:]
needle='  Call Parallel_Exchange_Surface(WallSZ)'
assert s.count(needle)==1
s=s.replace(needle,needle+'''
  ! Z is an affine periodic coordinate, not a periodic scalar. Keep the
  ! legacy physical spacing but unwrap all coordinate ghosts analytically.
  do kc=1-overLAP,nz_local+overLAP
    kc_global=K_offset(npz)+kc-1
    WallSZ(:,kc)=Lz_start+real(kc_global-1,rk)*(Lz_end-Lz_start)/real(Nz-1,rk)
  enddo
''')
s=s.replace('  call Parallel_Exchange(Z_grid)','  ! Z_grid already contains the affine coordinate ghosts; do not wrap them.')
helper='''
subroutine sf_symmetric_head(s,n,cluster,extent)
  implicit none
  integer,intent(in)::n
  real(8),intent(in)::cluster,extent
  real(8),intent(out)::s(n)
  real(8)::a,b,u,t
  integer::i
  if(n<2.or.cluster<=0.d0.or.2.d0*cluster>=extent)error stop 'Invalid symmetric head grid parameters'
  a=extent*cluster/(extent-2.d0*cluster)
  b=1.d0+2.d0*a/extent
  do i=1,n
    u=-1.d0+2.d0*real(i-1,8)/real(n-1,8)
    t=-1.d0+2.d0*abs(u)
    s(i)=sign(1.d0,u)*a*(1.d0+t)/(b-t)
  enddo
end subroutine sf_symmetric_head

'''
needle='end subroutine Initial_Grid'
s=s.replace(needle,needle+'\n'+helper,1)
p.write_text(s,encoding='latin-1')
print('Symmetric head distribution and affine coordinate ghosts repaired.')
