from pathlib import Path
import sys,json,re,hashlib,importlib.util
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
src=Path(r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/source_helpers/make_hifire_normal_profiles.py')
spec=importlib.util.spec_from_file_location('archive_reader',src);reader=importlib.util.module_from_spec(spec);spec.loader.exec_module(reader)
folder=Path(r'F:/其他/vadition case/sinM6A1/sinM6A1_non');index=folder/'Result_00000500.pvts'
whole,pieces=reader.parse_pvts(index);ni=whole[1]-whole[0]+1;nj=whole[3]-whole[2]+1;nk=whole[5]-whole[4]+1
wall=np.zeros((ni,nk,4));outer=np.zeros((ni,nk,3));count=np.zeros((ni,nk),dtype=int)
source_records=[];overlap_error=0.
for piece in pieces:
    f=folder/piece['source'];e,d=reader.read_vts_piece(f,['P'])
    i=slice(e[0]-whole[0],e[1]-whole[0]+1);k=slice(e[4]-whole[4],e[5]-whole[4]+1)
    values=np.stack([d[n][:,0,:] for n in ['X','Y','Z','P']],axis=-1)
    old=wall[i,k];n=count[i,k];mask=n>0
    if np.any(mask):overlap_error=max(overlap_error,float(np.max(abs(old[mask]/n[mask,None]-values[mask]))))
    wall[i,k]+=values;outer[i,k]+=np.stack([d[n][:,-1,:] for n in ['X','Y','Z']],axis=-1);count[i,k]+=1
    source_records.append(dict(name=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size))
assert np.all(count>0);wall/=count[:,:,None];outer/=count[:,:,None]
curves=np.load(R/'results/pointwise_short/plot_curves.npz');matches={}
for label in ['leeward','windward']:
    a=curves['cone_'+label+'_present'];matches[label]=dict(archived_curve_points=len(a),field_axial_nodes=ni)
    candidate_rows=[np.arange(ni)] if len(a)==ni else [np.arange(1,ni),np.arange(ni-1)] if len(a)==ni-1 else []
    if not candidate_rows:continue
    options=[]
    for rows in candidate_rows:
        errors=np.max(abs(50.4*wall[rows,:,3]-a[:,1,None]),axis=0)/max(abs(a[:,1]))
        best=int(np.argmin(errors));options.append((float(errors[best]),best,rows))
    error,best,rows=min(options,key=lambda x:x[0]);xyz=wall[:,best,:3]
    s=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))][rows]
    alpha=float(np.dot(a[:,0],s)/np.dot(a[:,0],a[:,0]))
    serr=float(np.max(abs(s-alpha*a[:,0]))/max(s))
    matches[label].update(global_k=whole[4]+best,field_rows=rows.tolist(),pressure_scaled_max_error=error,
                         coordinate_length_scale=alpha,coordinate_scaled_max_error=serr)
    # Circle fit in the meridional plane for the first rounded-nose nodes.
    xx=xyz[1:10,0];rr=np.linalg.norm(xyz[1:10,1:3],axis=1)
    c=np.linalg.lstsq(np.column_stack([2*xx,2*rr,np.ones(len(xx))]),xx**2+rr**2,rcond=None)[0]
    radius=float(np.sqrt(c[2]+c[0]**2+c[1]**2));matches[label]['fitted_nose_radius_coordinate_units']=radius
out=R/'inputs/pointwise_sources/cone';np.savez_compressed(out/'surface_geometry_pressure.npz',wall=wall,outer=outer)
result=dict(source_index=str(index),source_index_sha256=hashlib.sha256(index.read_bytes()).hexdigest(),
 whole_extent=whole,output_nodes=[ni,nj,nk],piece_count=len(pieces),overlap_max_error=overlap_error,
 source_records=source_records,curve_matches=matches,
 scope='Historical field-to-curve provenance; source code/configuration not inferred from folder names')
(R/'results/pointwise_short/cone_field_curve_match.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='source_records'},ensure_ascii=True,indent=2))
