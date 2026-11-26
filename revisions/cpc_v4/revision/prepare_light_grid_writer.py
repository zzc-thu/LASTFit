"""Select exact baseline geometry allocations; do not alter the solver initializer."""
from pathlib import Path
import re,json,hashlib
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_portability_repair'
source=(P/'src/Module_CFD.f90').read_text(encoding='utf8');alloc=[]
for m in re.finditer(r'(?im)^\s*allocate\((\w+)\(([^\r\n]+)\)\)\s*$',source):
 name=m[1]
 if re.fullmatch(r'(Wall\w+|Heta\w*|[XYZ]_grid(?:_total)?|Sxi_Surface(?:_total)?|Shock[HV](?:_total)?|Ucons0)',name,re.I):
  alloc += [' allocate('+name+'('+m[2]+'))',' '+name+'=0.d0']
assert len(alloc)>60,len(alloc)
template=(P/'tests/native_grid_template.f90').read_text(encoding='utf8')
template=template.replace('program native_grid_template','program native_hifire_grid_light').replace('call Initilize_SFSolver','call allocate_grid_only')
routine='''contains
subroutine allocate_grid_only
 integer::nx_min,nx_max,nz_min,nz_max,nz_total_max
 nx_min=1-overlap;nx_max=nx_local+overlap
 nz_min=1-overlap;nz_max=nz_local+overlap;nz_total_max=Nz+overlap
'''+ '\n'.join(alloc)+ '\nend subroutine allocate_grid_only\n'
template=template.replace('end program native_hifire_grid_light',routine+'end program native_hifire_grid_light')
out=P/'tests/native_hifire_grid_light.f90';out.write_text(template,encoding='utf8')
(R/'revision/light_grid_writer_source.json').write_text(json.dumps(dict(geometry_allocation_entries=len(alloc)//2,initializer_sha256=hashlib.sha256((P/'src/Module_CFD.f90').read_bytes()).hexdigest(),driver_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),solver_initializer_modified=False,geometry_formulas_modified=False),indent=2),encoding='utf8')
print('Geometry-only driver generated from exact source allocation declarations.')
