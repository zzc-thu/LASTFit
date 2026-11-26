from pathlib import Path
import sys,json,importlib.util,re,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
source=R/'inputs/pointwise_sources/hifire_profiles/make_hifire_normal_profiles.py'
spec=importlib.util.spec_from_file_location('native_vtk_reader',source);rd=importlib.util.module_from_spec(spec);spec.loader.exec_module(rd)
records=[]
for folder in sorted(Path('I:/Result').iterdir()):
    if not folder.is_dir():continue
    candidates=[folder,folder/'RESU',folder/'E-4']
    for d in candidates:
        masters=sorted(d.glob('*.pvts')) if d.is_dir() else []
        if not masters:continue
        # Prefer a nonlinear field when both total and perturbation masters exist.
        full=[p for p in masters if not p.name.lower().startswith('pert')]
        master=(full or masters)[-1]
        try:
            whole,pieces=rd.parse_pvts(master);f=d/pieces[0]['source']
            header=f.read_bytes()[:6000].split(b'<AppendedData')[0].decode('utf-8',errors='replace')
            names=re.findall(r'Name="([^"]+)"',header);wanted=[n for n in ['T','P','U','V','W','Rho'] if n in names]
            ext,a=rd.read_vts_piece(f,wanted)
            xyz=np.stack([a[x] for x in ['X','Y','Z']],axis=-1).astype(float);wall=xyz[:,0,:,:]
            kvariation=np.max(np.ptp(wall,axis=1),axis=0)
            t=a.get('T');p=a.get('P');vals=dict(
                folder=str(d),index=str(master),master_count=len(masters),extent=whole,
                source_piece=str(f),piece_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),fields=names,
                sample_xyz_min=np.min(xyz,axis=(0,1,2)).tolist(),sample_xyz_max=np.max(xyz,axis=(0,1,2)).tolist(),
                sample_wall_k_variation=kvariation.tolist(),
                sample_wall_xy_radius_range=[float(np.min(np.linalg.norm(wall[:,:,:2],axis=-1))),float(np.max(np.linalg.norm(wall[:,:,:2],axis=-1)))])
            if t is not None:vals.update(sample_T_range=[float(t.min()),float(t.max())],sample_wall_T_range=[float(t[:,0,:].min()),float(t[:,0,:].max())])
            if p is not None:vals['sample_P_range']=[float(p.min()),float(p.max())]
            cfgs=list(d.glob('*.cfg'))+list(folder.glob('*.cfg'))
            vals['nearby_configs']=[str(c) for c in cfgs]
            records.append(vals)
        except Exception as e:records.append(dict(folder=str(d),index=str(master),error=repr(e)))
out=R/'results/remaining_archive_probe';out.mkdir(exist_ok=True)
(out/'archive_geometry_and_wall_T.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(records,ensure_ascii=False,indent=2))
