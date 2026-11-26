from pathlib import Path
import sys,json,hashlib,shutil,importlib.util
R=Path(__file__).resolve().parents[1];D=R/'inputs/pointwise_sources';D.mkdir(exist_ok=True)
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=[]
def stage(p,folder):
    target=D/folder/p.name;target.parent.mkdir(parents=True,exist_ok=True)
    if not target.exists():shutil.copy2(p,target)
    assert sha(target)==sha(p)
    manifest.append(dict(source=str(p),copy=target.relative_to(R).as_posix(),sha256=sha(p),bytes=p.stat().st_size))
    return target
para=Path(r'F:/其他/vadition case/para')
for name in ['P_surface_present.dat','P_Surface_Zhong.dat','P_shock_present.dat','P_Shock_Zhong.dat',
 'W_surface_pre.dat','W_surface_Zhong.dat','W_shock_present.dat','W_Shock_Zhong.dat','Untitled2.m','slice.csv']:
    stage(para/name,'parabola')
for name in ['1.dat','span.dat','Zhong.dat','output.txt','Cp_compare.lay']:
    stage(Path(r'F:/其他/vadition case/round')/name,'cylinder')
for name in ['Lee_P_S_Li.dat','Lee_P_S_Zhu.dat','Wind_P_S_Li.dat','Wind_P_S_Zhu.dat','compare.m']:
    stage(Path(r'F:/其他/vadition case/sinM6A1')/name,'cone')
source=Path(r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/source_helpers/make_hifire_normal_profiles.py')
stage(source,'hifire_profiles')
spec=importlib.util.spec_from_file_location('old_profiles',source);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
mod.RESU_DIR=Path(r'I:/Result/Un_Hifire_fine/RESU');mod.PVTS_FILE=mod.RESU_DIR/'Result_00000179.pvts'
whole,pieces=mod.parse_pvts(mod.PVTS_FILE)
arrays={};metadata=[];used=set()
for station in [40,81,121]:
    for axis,k0 in [('long',41),('short',1)]:
        profile=mod.read_profile(whole,pieces,station,k0)
        piece=mod.find_piece(pieces,whole[0]+station-1,whole[4]+k0-1)
        extent,fields=mod.read_vts_piece(mod.RESU_DIR/piece['source'],['T'])
        wallx=float(fields['X'][whole[0]+station-1-extent[0],0,whole[4]+k0-1-extent[4]])
        key=f'{axis}_{station}'
        for variable in ['d','u','t']:arrays[key+'_'+variable]=profile[variable]
        metadata.append(dict(station_index=station,axis=axis,x_wall=wallx,x_wall_mm=1000*wallx,delta99=profile['delta99'],
                             T_range=[float(profile['t'].min()),float(profile['t'].max())],source_piece=piece['source']))
        used.add(piece['source'])
out=D/'hifire_profiles';out.mkdir(exist_ok=True)
np.savez_compressed(out/'profiles.npz',**arrays)
(out/'profiles_metadata.json').write_text(json.dumps(dict(original_index=str(mod.PVTS_FILE),original_index_sha256=sha(mod.PVTS_FILE),
  whole_extent=whole,profiles=metadata,source_version='Historical dataset; not recomputed with repaired solver'),ensure_ascii=False,indent=2),encoding='utf-8')
for name in sorted(used):stage(mod.RESU_DIR/name,'hifire_profiles/raw_pieces')
dtype=[('station','i4'),('axis','U6'),('h','f8'),('velocity','f8'),('temperature','f8')]
with (out/'profiles.csv').open('w',encoding='utf-8') as f:
    f.write('station_index,axis,h,velocity_magnitude,temperature\n')
    for p in metadata:
        key=f"{p['axis']}_{p['station_index']}"
        for h,u,t in zip(arrays[key+'_d'],arrays[key+'_u'],arrays[key+'_t']):
            f.write(f"{p['station_index']},{p['axis']},{h:.17g},{u:.17g},{t:.17g}\n")
(D/'source_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(staged_files=len(manifest),profile_count=len(metadata),profile_metadata=metadata),ensure_ascii=True,indent=2))
