from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'src/Shared_Linear_Maps.f90'
parts=['! Exact linear maps used by both the primal and its generated tangent.\n']
shapes={3:'(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)',4:'(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)',2:'(1-overlap:nx+overlap,1-overlap:nz+overlap)'}
for name,rank,plain,positive,negative in [
 ('sf_halo_scalar',3,'Parallel_Exchange','Parallel_Exchange_singularity','Parallel_Exchange_singularity_negative'),
 ('sf_halo_vector',4,'Parallel_Exchange_NumVar','Parallel_Exchange_singularity_numvar','Parallel_Exchange_singularity_numvar_negative_1'),
 ('sf_halo_surface',2,'Parallel_Exchange_Surface','Parallel_Exchange_singularity_surface','Parallel_Exchange_singularity_surface_negative')]:
    dims='nx,ny,nz,overlap' if rank!=2 else 'nx,nz,overlap'
    total=shapes[rank].replace('nz+overlap','nglobal+overlap')
    code=f'''subroutine {name}(f,{dims},parity)
 use SF_CFD_Global,only: modeltype,nglobal=>Nz
 use MPI_Global,only:{plain}
 implicit none
 integer,intent(in)::{dims},parity
 real(8),intent(inout)::f{shapes[rank]}
 real(8),allocatable::total(:{',:'*(rank-1)})
 if(modeltype /= 1 .and. parity /= 0) then
   allocate(total{total})
   total=0.d0
   if(parity == 1) then
     call {positive}(f,total)
   else
     call {negative}(f,total)
   endif
   deallocate(total)
 endif
 call {plain}(f)
end subroutine {name}

subroutine {name}_d(f,fd,{dims},parity)
 implicit none
 integer,intent(in)::{dims},parity
 real(8),intent(inout)::f{shapes[rank]},fd{shapes[rank]}
 call {name}(f,{dims},parity)
 call {name}(fd,{dims},parity)
end subroutine {name}_d
'''
    parts.append(code)

maps={
 'sf_surf_x':('Cal_Deri_SurfDxi_5th_ce',None,2),'sf_surf_z':('Cal_Deri_SurfDzeta_5th_ce',None,2),
 'sf_grad_x':('Cal_Deri_Dxi_5th_ce','Cal_Deri_Dxi_2nd_ce',3),
 'sf_grad_y':('Cal_Deri_Deta_5th_ce','Cal_Deri_Deta_2nd_ce',3),
 'sf_grad_z':('Cal_Deri_Dzeta_5th_ce_per','Cal_Deri_Dzeta_2nd_ce_per',3),
 'sf_up_x':('Cal_Deri_Dxi_5th_up_numvar','Cal_Deri_Dxi_1st_up_numvar',4),
 'sf_down_x':('Cal_Deri_Dxi_5th_do_numvar','Cal_Deri_Dxi_1st_do_numvar',4),
 'sf_up_y':('Cal_Deri_Deta_5th_up_numvar','Cal_Deri_Deta_1st_up_numvar',4),
 'sf_down_y':('Cal_Deri_Deta_5th_do_numvar','Cal_Deri_Deta_1st_do_numvar',4),
 'sf_up_z':('Cal_Deri_Dzeta_5th_up_per_numvar','Cal_Deri_Dzeta_1st_up_per_numvar',4),
 'sf_down_z':('Cal_Deri_Dzeta_5th_do_per_numvar','Cal_Deri_Dzeta_1st_do_per_numvar',4),
 'sf_center_x':('Cal_Deri_Dxi_5th_ce_numvar','Cal_Deri_Dxi_2nd_ce_numvar',4),
 'sf_center_y':('Cal_Deri_Deta_5th_ce_numvar','Cal_Deri_Deta_2nd_ce_numvar',4),
 'sf_center_z':('Cal_Deri_Dzeta_5th_ce_per_numvar','Cal_Deri_Dzeta_2nd_ce_per_numvar',4)}
for name,(fifth,first,rank) in maps.items():
    dims='nx,nz,overlap' if rank==2 else 'nx,ny,nz,overlap'
    using=f' use FD5_Order,only: {fifth}\n'
    if first:using+=f' use FD1st_order,only: {first}\n use SF_CFD_Global,only: Select_Scheme\n'
    call=f' call {fifth}(df,f)\n'
    if first:call=f' if(Select_Scheme == 1)then\n call {first}(df,f)\n else\n'+call+' endif\n'
    parts.append(f'''subroutine {name}(df,f,{dims})
{using} implicit none
 integer,intent(in)::{dims}
 real(8),intent(in)::f{shapes[rank]}
 real(8),intent(out)::df{shapes[rank]}
{call}end subroutine {name}

subroutine {name}_d(df,dfd,f,fd,{dims})
 implicit none
 integer,intent(in)::{dims}
 real(8),intent(in)::f{shapes[rank]},fd{shapes[rank]}
 real(8),intent(out)::df{shapes[rank]},dfd{shapes[rank]}
 call {name}(df,f,{dims})
 call {name}(dfd,fd,{dims})
end subroutine {name}_d
''')
out.write_text('\n'.join(parts),encoding='utf-8')
print(out.name)
