"""Extend the unchanged C02 family with independent analytic geometry checks."""
from pathlib import Path
p=Path(__file__).with_name('native_gcl.f90');s=p.read_text(encoding='utf-8')
s=s.replace(' call metric_diagnostics',' call metric_diagnostics\n call geometry_reference(tstart)',1)
s=s.replace(' call Calculate_Jaco\n end subroutine',
''' call Calculate_Jaco
 if(minval(jaco(1:nx_local,:,1:nz_local))<=0.d0)call MPI_Abort(MPI_COMM_WORLD,95,ierr)
 if(.not.all(ieee_is_finite(jaco(1:nx_local,:,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,96,ierr)
 end subroutine''',1)
code=''' subroutine geometry_reference(time)
 real(8),intent(in)::time
 integer::ii,jj,kk,gi,gk,c,d
 real(8)::r0,ph,et,hh,ddet,omega,s0,sr,sp,a2,a2r,a2p,fac,hr,hp0,hv
 real(8)::jacr(3,3),cof(3,3),vol0,m(3,3),bf(3),w0(3),ferr,berr
 real(8)::surface_r(3),surface_p(3),nv(3),nvr(3),nvp(3)
 real(8)::ef(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ev(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::eb(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 ef=0.d0;ev=0.d0;eb=0.d0;omega=2.d0*pi0
 do kk=1,nz_local
 gk=K_offset(npz)+kk-1;ph=(gk-1)*dphi
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 if(ModelType==1)then
   r0=-.6d0+(gi-1)*dr
   s0=1.d0+.1d0*cos(2.d0*r0)*cos(2.d0*ph)
   sr=-.2d0*sin(2.d0*r0)*cos(2.d0*ph);sp=-.2d0*cos(2.d0*r0)*sin(2.d0*ph)
   a2=.02d0*sin(2.d0*r0)*sin(ph);a2r=.04d0*cos(2.d0*r0)*sin(ph);a2p=.02d0*sin(2.d0*r0)*cos(ph)
 else
   r0=(gi-.5d0)*dr
   s0=1.d0+.1d0*r0**2*cos(2.d0*ph);sr=.2d0*r0*cos(2.d0*ph);sp=-.2d0*r0**2*sin(2.d0*ph)
   a2=.02d0*r0**3*cos(3.d0*ph);a2r=.06d0*r0**2*cos(3.d0*ph);a2p=-.06d0*r0**3*sin(3.d0*ph)
 endif
 fac=1.d0+moving*(.04d0*sin(omega*time)+a2*cos(omega*time))
 hh=.2d0*s0*fac
 hr=.2d0*(sr*fac+s0*moving*a2r*cos(omega*time))*dr
 hp0=.2d0*(sp*fac+s0*moving*a2p*cos(omega*time))*dphi
 hv=.2d0*s0*moving*omega*(.04d0*cos(omega*time)-a2*sin(omega*time))
 nv=[wallnormalx(ii,kk),wallnormaly(ii,kk),wallnormalz(ii,kk)]
 nvr=[wallnormalxdxi(ii,kk),wallnormalydxi(ii,kk),wallnormalzdxi(ii,kk)]
 nvp=[wallnormalxdzeta(ii,kk),wallnormalydzeta(ii,kk),wallnormalzdzeta(ii,kk)]
 surface_r=[wallsxdxi(ii,kk),wallsydxi(ii,kk),wallszdxi(ii,kk)]
 surface_p=[wallsxdzeta(ii,kk),wallsydzeta(ii,kk),wallszdzeta(ii,kk)]
 do jj=1,ny
   et=heta(ii,jj,kk);ddet=hetadeta(ii,jj,kk)
   jacr(:,1)=surface_r+(nvr*hh+nv*hr)*et
   jacr(:,2)=nv*hh*ddet
   jacr(:,3)=surface_p+(nvp*hh+nv*hp0)*et
   cof(1,:)=cross3(jacr(:,2),jacr(:,3))
   cof(2,:)=cross3(jacr(:,3),jacr(:,1))
   cof(3,:)=cross3(jacr(:,1),jacr(:,2))
   vol0=sum(jacr(:,1)*cof(1,:))
   if(vol0<=0.d0)call MPI_Abort(MPI_COMM_WORLD,97,ierr)
   m(1,:)=[dxidx(ii,jj,kk),dxidy(ii,jj,kk),dxidz(ii,jj,kk)]/jaco(ii,jj,kk)
   m(2,:)=[detadx(ii,jj,kk),detady(ii,jj,kk),detadz(ii,jj,kk)]/jaco(ii,jj,kk)
   m(3,:)=[dzetadx(ii,jj,kk),dzetady(ii,jj,kk),dzetadz(ii,jj,kk)]/jaco(ii,jj,kk)
   w0=nv*hv*et
   bf=[dxidt(ii,jj,kk),detadt(ii,jj,kk),dzetadt(ii,jj,kk)]/jaco(ii,jj,kk)
   do d=1,3
     bf(d)=bf(d)+sum(cof(d,:)*w0)
   enddo
   ferr=sqrt(sum((m-cof)**2)/sum(cof**2))
   berr=sqrt(sum(bf**2)/sum(cof**2))
   ef(:,ii,jj,kk)=ferr;ev(:,ii,jj,kk)=1.d0/(jaco(ii,jj,kk)*vol0)-1.d0;eb(:,ii,jj,kk)=berr
 enddo
 enddo
 enddo
 call emit_norms('cofactor_analytic_relative_error',ef)
 call emit_norms('volume_analytic_relative_error',ev)
 call emit_norms('grid_flux_analytic_error',eb)
 end subroutine
 function cross3(a,b)result(c)
 real(8),intent(in)::a(3),b(3)
 real(8)::c(3)
 c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
 end function
'''
s=s.replace(' subroutine metric_diagnostics',code+' subroutine metric_diagnostics',1)
p.write_text(s,encoding='utf-8')
# The affine control has a different analytic geometry; do not add the curved
# reference there. It continues to output the original 27 measured quantities.
p=Path(__file__).with_name('analyze_gcl.py');s=p.read_text(encoding='utf-8')
s=s.replace("'integrated_uniform_drift']","'integrated_uniform_drift','cofactor_analytic_relative_error','volume_analytic_relative_error','grid_flux_analytic_error']")
s=s.replace('assert len(result)==27','assert len(result) in [27,36]')
p.write_text(s,encoding='utf-8')
print('Added analytic cofactor, volume, grid-velocity flux and stage positivity checks.')
