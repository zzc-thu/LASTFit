program native_mpi_output_buffer
 use SF_CFD_Global,only:Nx,Ny,Nz,nx_local
 use MPI_Global
 implicit none
 real(8),allocatable::field(:,:),received(:,:)
 integer::i,j,gi,unit_number,bad
 call Parallel_Initilize
 Nx=13;Ny=7;Nz=8;npx0=NumProcess;npz0=1
 call Parallel_SplitXZ
 allocate(field(1-overlap:nx_local+overlap,Ny))
 do j=1,Ny
 do i=1-overlap,nx_local+overlap
  gi=I_offset(npx)+i-1;field(i,j)=real(gi+100*j,8)
 enddo
 enddo
 unit_number=91
 if(MyId==0)open(unit=unit_number,file='gather.bin',form='unformatted',status='new')
 call Parallel_OutputFunction(unit_number,field,Nx,Ny,nx_local,Ny)
 bad=0
 if(MyId==0)then
  close(unit_number);allocate(received(Nx,Ny))
  open(unit=unit_number,file='gather.bin',form='unformatted',status='old');read(unit_number)received;close(unit_number)
  do j=1,Ny
  do i=1,Nx
   if(received(i,j)/=real(i+100*j,8))bad=1
  enddo
  enddo
  open(unit=unit_number,file='gather_contract.csv',status='new')
  write(unit_number,'(a)')'quantity,value'
  write(unit_number,'(a,i0)')'MPI_ranks,',NumProcess
  write(unit_number,'(a,i0)')'buffer_capacity_bytes,',8_8*IBUFFER_SIZE
  write(unit_number,'(a,i0)')'exact_field_mismatch,',bad
  close(unit_number)
 endif
 call MPI_Bcast(bad,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
 if(bad/=0)call MPI_Abort(MPI_COMM_WORLD,99,ierr)
 call MPI_Finalize(ierr)
end program
