"""Native C02 diagnostics, using frozen production metrics/FD/split-flux code."""
from pathlib import Path
import re,json,hashlib
here=Path(__file__).resolve().parent;case=here.parent;v4=case.parents[1]
solver=v4/'code/LASTFit_gcl_repair'
source=(solver/'src/Unified_Primal.f90').read_text(encoding='utf-8')
m=re.search(r'(?m)^\s*rho\(i,j,k\)\s*=\s*ucons0',source);assert m
start=source.rfind('    do k=',0,m.start())
end=source.index('    call sf_outlet',m.end())
kernel=source[start:end].replace('ny_local','ny')
assert 'sf_project' not in kernel and 'sf_outlet' not in kernel
assert all(n in kernel for n in ['sigma_xi','sf_up_x','sf_down_z'])
(here/'extracted_production_uniform_flux.f90').write_text(kernel,encoding='utf-8')
surface=['wallsx','wallsy','wallsz','wallsxdxi','wallsydxi','wallszdxi','wallsxdzeta','wallsydzeta','wallszdzeta',
 'wallnormalx','wallnormaly','wallnormalz','wallnormalxdxi','wallnormalydxi','wallnormalzdxi',
 'wallnormalxdzeta','wallnormalydzeta','wallnormalzdzeta','shockh','shockv','shockhdxi','shockhdzeta','shockvdxi','shockvdzeta',
 'shocknormalx','shocknormaly','shocknormalz','shockxtau','shockytau','shockztau','shockvn','ax_tau','ay_tau','az_tau']
surf_total=['shockh_total','shockhdxi_total','shockhdzeta_total','shockv_total','shockvdxi_total','shockvdzeta_total']
volume=['x_grid','y_grid','z_grid','dxdxi','dydxi','dzdxi','dxdeta','dydeta','dzdeta','dxdzeta','dydzeta','dzdzeta',
 'dxidx','dxidy','dxidz','detadx','detady','detadz','dzetadx','dzetady','dzetadz','nablaxi','nablaeta','nablazeta',
 'jaco','invjacodt','dxidt','detadt','dzetadt','heta','hetadxi','hetadeta','hetadzeta',
 'rho','u','v','w','p','t','cs','bigu_xi','bigu_eta','bigu_zeta']
vol_total=['x_grid_total','y_grid_total','z_grid_total']
vectors=['ucons0','invf','invg','invh','invfhat','invghat','invhhat','fp','gp','hp','fm','gm','hm',
 'fpdxi','fmdxi','gpdeta','gmdeta','hpdzeta','hmdzeta','invflux','dUcons0']
alloc=''
for name in surface:alloc+=f' allocate({name}(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap));{name}=0.d0\n'
for name in surf_total:alloc+=f' allocate({name}(1-overlap:nx_local+overlap,1-overlap:nz+overlap));{name}=0.d0\n'
for name in volume:alloc+=f' allocate({name}(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));{name}=0.d0\n'
for name in vol_total:alloc+=f' allocate({name}(1-overlap:nx_local+overlap,ny,1-overlap:nz+overlap));{name}=0.d0\n'
for name in vectors:alloc+=f' allocate({name}(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap));{name}=0.d0\n'
program=r'''
program native_gcl
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global
 use,intrinsic::ieee_arithmetic
 implicit none
 integer::i,j,k,l,ig,kg,level,moving,nstep,step,iv,reg,uu,dtfactor
 real(8)::dr,dphi,rad,phi,eta0,nn(3),dn(3),un(3),dnormal(3),nlen,shape0,phase0,phase1
 real(8)::pi0,tstart,tend,dt,tnow,timecheck,hcheck,volweight,rrms(2),rmax(2),dummy(5)
 real(8)::fixed_state(5),spacetime(4),squared(5),maxima(5),sumw,allw
 real(8),allocatable::qold(:,:,:,:),rk1(:,:,:,:),rk2(:,:,:,:),rk3(:,:,:,:),rk4(:,:,:,:)
 real(8),allocatable::central(:,:,:,:),diagnostic(:,:,:,:),work1(:,:,:,:),work2(:,:,:,:),work3(:,:,:,:)
 real(8),allocatable::volume_time(:,:,:),volm2(:,:,:),volm1(:,:,:),volp1(:,:,:),volp2(:,:,:)
 real(8),allocatable::jacobian_time_error(:,:,:)
 character(120)::arg
 call MPI_Init(ierr)
 call MPI_Comm_rank(MPI_COMM_WORLD,MyId,ierr)
 call MPI_Comm_size(MPI_COMM_WORLD,NumProcess,ierr)
 If_parallel=NumProcess>1
 call get_command_argument(1,arg);read(arg,*)ModelType
 call get_command_argument(2,arg);read(arg,*)level
 call get_command_argument(3,arg);read(arg,*)moving
 dtfactor=1;call get_command_argument(4,arg)
 if(len_trim(arg)>0)read(arg,*)dtfactor
 nx=12*2**(level-1)
 if(ModelType==1)nx=nx+1
 ny=8*2**(level-1)+1;nz=12*2**(level-1)
 npx0=1;npz0=1
 if(NumProcess==4)then
 npx0=2;npz0=2
 endif
 call Parallel_SplitXZ
 Select_Scheme=5;AnalysisType=2
 gamma=1.4d0;mach_ref=6.d0;re_ref=1.d4;pr_ref=.72d0;csthlnd_ref=2.d0
 rho_inf=1.d0;u_inf=.4d0;v_inf=.03d0;w_inf=.02d0;p_inf=1.d0/(gamma*mach_ref**2)
 call utocv_cpg1(rho_inf,u_inf,v_inf,w_inf,p_inf,fixed_state,gamma)
 pi0=4.d0*atan(1.d0);tstart=.17d0;tend=.001d0;nstep=10*dtfactor;dt=tend/nstep
 dr=1.2d0/(nx-1)
 if(ModelType/=1)dr=1.2d0/nx
 dphi=2.d0*pi0/nz
!ALLOCATIONS!
 call Parallel_Allocate
 allocate(qold,mold=ucons0);allocate(rk1,mold=ucons0);allocate(rk2,mold=ucons0)
 allocate(rk3,mold=ucons0);allocate(rk4,mold=ucons0)
 allocate(central,mold=ucons0);allocate(diagnostic,mold=ucons0)
 allocate(work1,mold=ucons0);allocate(work2,mold=ucons0);allocate(work3,mold=ucons0)
 central=0.d0;diagnostic=0.d0;work1=0.d0;work2=0.d0;work3=0.d0
 allocate(volume_time,mold=jaco);allocate(volm2,mold=jaco);allocate(volm1,mold=jaco)
 allocate(volp1,mold=jaco);allocate(volp2,mold=jaco);allocate(jacobian_time_error,mold=jaco)
 do k=1-overlap,nz_local+overlap
 kg=K_offset(npz)+k-1;phi=(kg-1)*dphi
 do i=1-overlap,nx_local+overlap
 ig=I_offset(npx)+i-1
 if(ModelType==1)then
 rad=-.6d0+(ig-1)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad;wallsz(i,k)=phi
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=dr;wallszdxi(i,k)=0.d0
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=0.d0;wallszdzeta(i,k)=dphi
 nn=[-1.d0,rad,0.d0];dn=[0.d0,dr,0.d0]
 else
 rad=(ig-.5d0)*dr
 wallsx(i,k)=.5d0*rad**2;wallsy(i,k)=rad*cos(phi);wallsz(i,k)=2.d0*rad*sin(phi)
 wallsxdxi(i,k)=rad*dr;wallsydxi(i,k)=cos(phi)*dr;wallszdxi(i,k)=2.d0*sin(phi)*dr
 wallsxdzeta(i,k)=0.d0;wallsydzeta(i,k)=-rad*sin(phi)*dphi;wallszdzeta(i,k)=2.d0*rad*cos(phi)*dphi
 nn=[-1.d0,rad*cos(phi),.5d0*rad*sin(phi)];dn=[0.d0,cos(phi)*dr,.5d0*sin(phi)*dr]
 endif
 nlen=sqrt(sum(nn**2));un=nn/nlen;dnormal=(dn-un*sum(un*dn))/nlen
 wallnormalx(i,k)=un(1);wallnormaly(i,k)=un(2);wallnormalz(i,k)=un(3)
 wallnormalxdxi(i,k)=dnormal(1);wallnormalydxi(i,k)=dnormal(2);wallnormalzdxi(i,k)=dnormal(3)
 dn=0.d0
 if(ModelType/=1)dn=[0.d0,-rad*sin(phi)*dphi,.5d0*rad*cos(phi)*dphi]
 dnormal=(dn-un*sum(un*dn))/nlen
 wallnormalxdzeta(i,k)=dnormal(1);wallnormalydzeta(i,k)=dnormal(2);wallnormalzdzeta(i,k)=dnormal(3)
 do j=1,ny
 eta0=real(j-1,8)/(ny-1)
 heta(i,j,k)=eta0+.06d0/pi0*sin(pi0*eta0)
 hetadeta(i,j,k)=(1.d0+.06d0*cos(pi0*eta0))/(ny-1)
 enddo
 enddo
 enddo
 call set_geometry(tstart)
 if(minval(jaco(1:nx_local,:,1:nz_local))<=0.d0)call MPI_Abort(MPI_COMM_WORLD,91,ierr)
 if(.not.all(ieee_is_finite(jaco)))call MPI_Abort(MPI_COMM_WORLD,92,ierr)
 ! Independent five-point time derivative of the *computed* determinant.
 hcheck=1.d-4
 volume_time=invjacodt
 call set_geometry(tstart-2.d0*hcheck);volm2=1.d0/jaco
 call set_geometry(tstart-hcheck);volm1=1.d0/jaco
 call set_geometry(tstart+hcheck);volp1=1.d0/jaco
 call set_geometry(tstart+2.d0*hcheck);volp2=1.d0/jaco
 call set_geometry(tstart)
 jacobian_time_error=((volm2-8.d0*volm1+8.d0*volp1-volp2)/(12.d0*hcheck)-volume_time)*jaco
 call metric_diagnostics
 call uniform_state
 call evaluate_inviscid
 call sf_center_x(work1,invfhat,nx_local,ny,nz_local,overlap)
 call sf_center_y(work2,invghat,nx_local,ny,nz_local,overlap)
 call sf_center_z(work3,invhhat,nx_local,ny,nz_local,overlap)
 do k=1,nz_local
 do j=1,ny
 do i=1,nx_local
 central(:,i,j,k)=-(work1(:,i,j,k)+work2(:,i,j,k)+work3(:,i,j,k) &
                    +fixed_state*invjacodt(i,j,k))*jaco(i,j,k)
 enddo
 enddo
 enddo
 call emit_norms('uniform_split_rhs',dUcons0)
 call emit_norms('uniform_central_rhs',central)
 call emit_norms('metric_LF_dissipation',dUcons0-central)
 call emit_norms('volume_time_derivative_error',spread(jacobian_time_error,1,5))
 call dump_global('initial_rhs.bin',dUcons0)
 call uniform_state
 do step=1,nstep
 tnow=tstart+(step-1)*dt
 qold=ucons0
 call set_geometry(tnow);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk1=dUcons0
 ucons0=qold+.5d0*dt*rk1
 call set_geometry(tnow+.5d0*dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk2=dUcons0
 ucons0=qold+.5d0*dt*rk2
 call set_geometry(tnow+.5d0*dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk3=dUcons0
 ucons0=qold+dt*rk3
 call set_geometry(tnow+dt);call exact_boundaries;call evaluate_inviscid;call zero_boundary_rhs
 rk4=dUcons0
 ucons0=qold+dt/6.d0*(rk1+2.d0*rk2+2.d0*rk3+rk4)
 call exact_boundaries
 if(.not.all(ieee_is_finite(ucons0(:,1:nx_local,:,1:nz_local))))call MPI_Abort(MPI_COMM_WORLD,93,ierr)
 enddo
 do l=1,5
 diagnostic(l,:,:,:)=ucons0(l,:,:,:)-fixed_state(l)
 enddo
 call emit_norms('integrated_uniform_drift',diagnostic)
 call dump_global('final_drift.bin',diagnostic)
 if(MyId==0)then
 open(newunit=uu,file='completed.json',status='replace')
 write(uu,'(a)')'{"native_completed":true}'
 close(uu)
 endif
 call MPI_Finalize(ierr)
 contains
 subroutine set_geometry(time)
 real(8),intent(in)::time
 real(8)::r0,ph,a1,a2
 integer::ii,kk,gi,gk
 do kk=1-overlap,nz_local+overlap
 gk=K_offset(npz)+kk-1;ph=(gk-1)*dphi
 do ii=1-overlap,nx_local+overlap
 gi=I_offset(npx)+ii-1
 if(ModelType==1)then
 r0=-.6d0+(gi-1)*dr
 shape0=1.d0+.1d0*cos(2.d0*r0)*cos(2.d0*ph)
 a2=.02d0*sin(2.d0*r0)*sin(ph)
 else
 r0=(gi-.5d0)*dr
 shape0=1.d0+.1d0*r0**2*cos(2.d0*ph)
 a2=.02d0*r0**3*cos(3.d0*ph)
 endif
 a1=.04d0
 shockh(ii,kk)=.2d0*shape0*(1.d0+moving*(a1*sin(2.d0*pi0*time)+a2*cos(2.d0*pi0*time)))
 shockv(ii,kk)=.2d0*shape0*moving*2.d0*pi0*(a1*cos(2.d0*pi0*time)-a2*sin(2.d0*pi0*time))
 enddo
 enddo
 call Calculate_Jaco
 end subroutine
 subroutine uniform_state
 integer::ll
 do ll=1,5
 ucons0(ll,:,:,:)=fixed_state(ll)
 enddo
 end subroutine
 subroutine exact_boundaries
 integer::ii,jj,kk,ll,gi
 do kk=1-overlap,nz_local+overlap
 do ii=1-overlap,nx_local+overlap
 gi=I_offset(npx)+ii-1
 do jj=1,ny
 if(jj==1 .or. jj==ny .or. gi>=nx .or. (ModelType==1 .and. gi<=1))then
 ucons0(:,ii,jj,kk)=fixed_state
 endif
 enddo
 enddo
 enddo
 end subroutine
 subroutine zero_boundary_rhs
 integer::ii,jj,kk,gi
 do kk=1,nz_local
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 do jj=1,ny
 if(jj==1 .or. jj==ny .or. gi==nx .or. (ModelType==1 .and. gi==1))dUcons0(:,ii,jj,kk)=0.d0
 enddo
 enddo
 enddo
 end subroutine
 subroutine evaluate_inviscid
 integer::i,j,k,l
 real(8)::sigma_xi,sigma_eta,sigma_zeta,cs_xi,cs_eta,cs_zeta
 real(8)::lf_sigma(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),lf_alpha(3)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
!KERNEL!
 do k=1,nz_local
 do j=1,ny
 do i=1,nx_local
 dUcons0(:,i,j,k)=-(fpdxi(:,i,j,k)+fmdxi(:,i,j,k)+gpdeta(:,i,j,k)+gmdeta(:,i,j,k) &
                  +hpdzeta(:,i,j,k)+hmdzeta(:,i,j,k)+ucons0(:,i,j,k)*invjacodt(i,j,k))*jaco(i,j,k)
 enddo
 enddo
 enddo
 end subroutine
 subroutine metric_diagnostics
 real(8)::fld(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddy(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::ddz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 integer::component,ll
 do component=1,4
 select case(component)
 case(1);fld=dxidx/jaco
 case(2);fld=dxidy/jaco
 case(3);fld=dxidz/jaco
 case(4);fld=dxidt/jaco
 end select
 call sf_grad_x(ddx,fld,nx_local,ny,nz_local,overlap)
 select case(component)
 case(1);fld=detadx/jaco
 case(2);fld=detady/jaco
 case(3);fld=detadz/jaco
 case(4);fld=detadt/jaco
 end select
 call sf_grad_y(ddy,fld,nx_local,ny,nz_local,overlap)
 select case(component)
 case(1);fld=dzetadx/jaco
 case(2);fld=dzetady/jaco
 case(3);fld=dzetadz/jaco
 case(4);fld=dzetadt/jaco
 end select
 call sf_grad_z(ddz,fld,nx_local,ny,nz_local,overlap)
 fld=(ddx+ddy+ddz)
 if(component==4)fld=fld+invjacodt
 fld=fld*jaco
 do ll=1,5
 diagnostic(ll,:,:,:)=fld
 enddo
 select case(component)
 case(1);call emit_norms('metric_identity_x',diagnostic)
 case(2);call emit_norms('metric_identity_y',diagnostic)
 case(3);call emit_norms('metric_identity_z',diagnostic)
 case(4);call emit_norms('time_GCL',diagnostic)
 end select
 enddo
 end subroutine
 subroutine emit_norms(name,field)
 character(*),intent(in)::name
 real(8),intent(in)::field(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::sums(3),maxs(3),weights(3),gsums(3),gmaxs(3),gweights(3),xx,et,volume0,normvalue
 integer::ii,jj,kk,gi,rr,uu0
 logical::chosen(3)
 sums=0.d0;maxs=0.d0;weights=0.d0
 do kk=1,nz_local
 do jj=1,ny
 et=real(jj-1,8)/(ny-1)
 do ii=1,nx_local
 gi=I_offset(npx)+ii-1
 if(ModelType==1)then
 xx=-.6d0+(gi-1)*dr
 chosen(2)=abs(xx)<=.4d0 .and. et>=.2d0 .and. et<=.8d0
 chosen(3)=abs(xx)<=.15d0 .and. et>=.1d0 .and. et<=.9d0
 else
 xx=(gi-.5d0)*dr
 chosen(2)=xx>=.2d0 .and. xx<=1.d0 .and. et>=.2d0 .and. et<=.8d0
 chosen(3)=xx<=.2d0 .and. et>=.1d0 .and. et<=.9d0
 endif
 chosen(1)=.true.;volume0=1.d0/jaco(ii,jj,kk)
 normvalue=sum(field(:,ii,jj,kk)**2)/5.d0
 do rr=1,3
 if(chosen(rr))then
 sums(rr)=sums(rr)+normvalue*volume0
 weights(rr)=weights(rr)+volume0
 maxs(rr)=max(maxs(rr),maxval(abs(field(:,ii,jj,kk))))
 endif
 enddo
 enddo
 enddo
 enddo
 call MPI_Allreduce(sums,gsums,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(weights,gweights,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 call MPI_Allreduce(maxs,gmaxs,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(.not.all(ieee_is_finite(gsums)))call MPI_Abort(MPI_COMM_WORLD,94,ierr)
 if(MyId==0)then
 open(newunit=uu0,file='metrics.csv',position='append',status='unknown')
 do rr=1,3
 write(uu0,'(a,",",i0,2(",",es24.16))')name,rr,sqrt(gsums(rr)/max(gweights(rr),tiny(1.d0))),gmaxs(rr)
 enddo
 close(uu0)
 endif
 end subroutine
 subroutine dump_global(filename,field)
 character(*),intent(in)::filename
 real(8),intent(in)::field(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),allocatable::local(:,:,:,:),global(:,:,:,:)
 integer::ii,kk,uu0
 allocate(local(5,nx,ny,nz),global(5,nx,ny,nz))
 local=0.d0
 ii=I_offset(npx);kk=K_offset(npz)
 local(:,ii:ii+nx_local-1,:,kk:kk+nz_local-1)=field(:,1:nx_local,:,1:nz_local)
 call MPI_Reduce(local,global,5*nx*ny*nz,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
 open(newunit=uu0,file=filename,access='stream',form='unformatted',status='replace')
 write(uu0)nx,ny,nz,global
 close(uu0)
 endif
 end subroutine
end program
'''
program=program.replace('!ALLOCATIONS!',alloc).replace('!KERNEL!',kernel)
# Portable Fortran source line lengths. No long character literals are split.
lines=[]
for line in program.splitlines():
    while len(line)>124 and not line.lstrip().startswith('!'):
        cut=max(line.rfind(',',0,118)+1,line.rfind(' ',0,118))
        assert cut>8,line
        lines.append(line[:cut]+' &');line=' & '+line[cut:].lstrip()
    lines.append(line)
(here/'native_gcl.f90').write_text('\n'.join(lines)+'\n',encoding='utf-8')
meta=dict(production_source='code/LASTFit_gcl_repair/src/Unified_Primal.f90',source_sha256=hashlib.sha256((solver/'src/Unified_Primal.f90').read_bytes()).hexdigest(),kernel_extracted_lines=[source[:start].count('\n')+1,source[:end].count('\n')],kernel_sha256=hashlib.sha256(kernel.encode('utf-8')).hexdigest(),boundary_policy='Exact uniform state at open eta boundaries and radial outflow/inflow; periodic zeta and actual polar continuation. No RH/no-slip/LODI imposed.',equations='Inviscid production split-flux path; same native FD/MPI callbacks and production Calculate_Jaco. No viscous or physical shock acceleration boundary update.',initial_state=dict(rho=1,u=.4,v=.03,w=.02,p='1/(1.4*6^2)'),gamma=1.4,Mach_ref=6,eta_distribution='eta+0.06/pi*sin(pi*eta)',levels=dict(regular=[[13,9,12],[25,17,24],[49,33,48]],polar=[[12,9,12],[24,17,24],[48,33,48]]),time_start=.17,time_duration=.001,dt=.0001,steps=10,independent_time_derivative='5-point centered difference with h=1e-4',frequency_policy='No manuscript forcing, sampling, data or post-processing modified. Grid-motion frequency in this isolated test is an independent diagnostic parameter.')
(case/'protocol.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print('Prepared native C02 driver, extracted production flux kernel and protocol.')
