from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=R/'code/LASTFit_implicit_repair/tests/native_case_preflight.f90'
s=p.read_text(encoding='utf-8')
s=s.replace('real(8)::local(8),global_min(8),global_max(8),d0',
'''real(8)::local(8),global_min(8),global_max(8),d0,head0(50),head1(51),head2(101),head_error
 real(8),allocatable::data0(:,:,:,:),data1(:,:,:,:),surface0(:,:,:),surface1(:,:,:)''')
s=s.replace('integer::i,j,k,unit0,bad,global_bad','integer::i,j,k,unit0,bad,global_bad,ix,kz')
s=s.replace(' call Parallel_Initilize',''' call sf_symmetric_head(head0,50,.2d0,1.d0)
 call sf_symmetric_head(head1,51,.2d0,1.d0)
 call sf_symmetric_head(head2,101,.2d0,1.d0)
 head_error=max(maxval(abs(head0+head0(50:1:-1))),maxval(abs(head1+head1(51:1:-1))), &
                maxval(abs(head1-head2(1:101:2))))
 if(head_error>1.d-14.or.any(head0(2:50)<=head0(1:49)).or.any(head1(2:51)<=head1(1:50))) &
   error stop 'Invalid symmetric/nested head distribution'
 if(abs(head0(1)+1.d0)>1.d-14.or.abs(head0(50)-1.d0)>1.d-14.or.abs(head1(26))>1.d-14) &
   error stop 'Invalid head endpoints or midpoint'
 call Parallel_Initilize''',1)
s=s.replace("   write(unit0,'(a)')'quantity,min_rank_value,max_rank_value'", "   write(unit0,'(a)')'quantity,min_rank_value,max_rank_value'\n   write(unit0,'(a,2(\",\",es24.16))')'head_distribution_error',head_error,head_error")
needle=' call MPI_Finalize(ierr)'
s=s.replace(needle,''' allocate(data0(14,nx,ny,nz),data1(14,nx,ny,nz),surface0(3,nx,nz),surface1(3,nx,nz))
 data0=0.d0;surface0=0.d0
 do k=1,nz_local
 kz=K_offset(npz)+k-1
 do i=1,nx_local
 ix=I_offset(npx)+i-1
   surface0(:,ix,kz)=[shockh(i,k),shockv(i,k),shockac(i,k)]
 do j=1,ny
   data0(1:3,ix,j,kz)=[x_grid(i,j,k),y_grid(i,j,k),z_grid(i,j,k)]
   data0(4:8,ix,j,kz)=ucons0(:,i,j,k)
   data0(9,ix,j,kz)=jaco(i,j,k)
   data0(10:14,ix,j,kz)=dUcons0(:,i,j,k)
 enddo
 enddo
 enddo
 call MPI_Reduce(data0,data1,size(data0),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 call MPI_Reduce(surface0,surface1,size(surface0),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
   open(newunit=unit0,file='preflight_fields.bin',form='unformatted',access='stream',status='replace')
   write(unit0)nx,ny,nz,data1,surface1
   close(unit0)
 endif
'''+needle)
target=R/'revision/native_case_preflight_extended.f90'
target.write_text(s,encoding='utf-8')
print('Extended preflight template staged; current native-test sources unchanged.')
