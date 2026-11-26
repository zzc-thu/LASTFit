"""Compare implemented Vt against an independently generated AD derivative of V.

Retain the five-point result as a roundoff-sensitive diagnostic, not its proxy.
"""
from pathlib import Path
import json
p=Path(__file__).with_name('native_gcl.f90');s=p.read_text(encoding='utf-8')
s=s.replace(" call emit_norms('volume_time_derivative_error',spread(jacobian_time_error,1,5))",
" call emit_norms('volume_time_five_point_error',spread(jacobian_time_error,1,5))\n call volume_direction_check")
code=''' subroutine volume_direction_check
 real(8)::w0(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::zero0(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::a0(3,3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),ad0(3,3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::at0(3,3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),atd0(3,3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::b0(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),bd0(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::v0(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),vd0(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::vt0(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),vtd0(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::dr0(3,3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 integer::ii,jj,kk
 zero0=0.d0
 do kk=1-overlap,nz_local+overlap
 do jj=1,ny
 do ii=1-overlap,nx_local+overlap
 w0(1,ii,jj,kk)=wallnormalx(ii,kk)*shockv(ii,kk)*heta(ii,jj,kk)
 w0(2,ii,jj,kk)=wallnormaly(ii,kk)*shockv(ii,kk)*heta(ii,jj,kk)
 w0(3,ii,jj,kk)=wallnormalz(ii,kk)*shockv(ii,kk)*heta(ii,jj,kk)
 enddo
 enddo
 enddo
 call sf_gcl_geometry_d(x_grid,w0(1,:,:,:),y_grid,w0(2,:,:,:),z_grid,w0(3,:,:,:), &
   w0(1,:,:,:),zero0,w0(2,:,:,:),zero0,w0(3,:,:,:),zero0,nx_local,ny,nz_local,overlap, &
   a0,ad0,at0,atd0,v0,vd0,vt0,vtd0,b0,bd0,dr0)
 call emit_norms('volume_time_derivative_error',spread((vd0-invjacodt)*jaco,1,5))
 end subroutine
'''
s=s.replace(' subroutine geometry_reference',code+' subroutine geometry_reference',1)
# Keep free form below the parser/compiler limit.
out=[]
for line in s.splitlines():
 while len(line)>125 and not line.lstrip().startswith('!'):
  cut=max(i+1 for i,c in enumerate(line[:119]) if c==',');out.append(line[:cut]+' &');line='      & '+line[cut:].lstrip()
 out.append(line)
p.write_text('\n'.join(out)+'\n',encoding='utf-8')
p=Path(__file__).with_name('analyze_gcl.py');s=p.read_text(encoding='utf-8').replace('in [27,36]','in [27,39]')
s=s.replace("'grid_flux_analytic_error']","'grid_flux_analytic_error','volume_time_five_point_error']")
p.write_text(s,encoding='utf-8')
p=Path(__file__).resolve().parents[1]/'protocol.json';j=json.loads(p.read_text(encoding='utf-8'))
j['volume_time_derivative_error']='Generated geometry AD directional derivative of V with dR=w, dW=0, versus implemented Vt; multiplied by J.'
j['volume_time_five_point_error']='Original independent five-point dV/dt, h=1e-4, retained without overwriting; spatial differencing amplifies time-subtraction roundoff.'
j['additional_geometry_checks']='Analytic cofactors, analytic volume, analytic grid-velocity flux; positive finite J at every prescribed-time geometry call.'
p.write_text(json.dumps(j,indent=2),encoding='utf-8')
print('Added independently generated volume-direction check; retained finite-difference diagnostic.')
