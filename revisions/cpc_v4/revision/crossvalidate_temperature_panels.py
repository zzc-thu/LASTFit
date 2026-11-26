"""Cross-check the two independent published panels, without CFD data.

This verifies digitisation, level order and contour topology, not independent
experimental validation. Never average, splice or align the two methods.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
OUT=R/'results/temperature_crossvalidation'

def physical(p,g):
    return np.c_[1+(p[:,0]-g['outlet_shear']*p[:,1]-g['outlet_intercept'])/g['x_pixels_per_radius'],
        (g['flow_axis_pixel_y']+g['flow_axis_slope']*(p[:,0]-g['flow_axis_pixel_x_reference'])-p[:,1])/g['y_pixels_per_radius']]

def cross(a,b):return a[0]*b[1]-a[1]*b[0]

def repair_annotation_loop(paths,image):
    """Remove a source-vector splice loop beneath the printed numeral 4."""
    p=paths['segment_002']
    ids=np.flatnonzero((p[:,0]>318)&(p[:,1]>1020)&(p[:,1]<1050))
    a=int(ids[np.argmin(abs(p[ids,1]-1025))]);b=int(ids[np.argmin(abs(p[ids,1]-1045))])
    assert a<b
    left,right=p[a],p[b]
    u=left-p[max(0,a-20)];u/=np.linalg.norm(u)
    v=p[min(len(p)-1,b+20)]-right;v/=np.linalg.norm(v)
    chord=np.linalg.norm(right-left);t=np.linspace(0,1,100)[:,None]
    link=(2*t**3-3*t*t+1)*left+(t**3-2*t*t+t)*u*chord+(-2*t**3+3*t*t)*right+(t**3-t*t)*v*chord
    distances=[]
    for x,y in link:
        ix,iy=int(round(x)),int(round(y));x0=max(0,ix-5);y0=max(0,iy-5)
        ink=np.argwhere(image[y0:iy+6,x0:ix+6]<128)
        distances.append(float(np.min(np.hypot(ink[:,1]+x0-x,ink[:,0]+y0-y))))
    assert max(distances)<1.7,max(distances)
    paths['segment_002']=np.vstack([p[:a],link,p[b+1:]])
    return dict(component='segment_002',source_interval=[left.tolist(),right.tolist()],
        reason='Small self-crossing introduced by the previous numeral-4 vector splice.',
        rule='C1 Hermite interpolation from that same source curve on the two sides, verified against native ink.',
        max_native_ink_distance_pixels=max(distances),CFD_used=False)

def smooth_font_splices(paths,image):
    """Smooth only the printed-label intervals using each source curve itself."""
    specs=[('segment_004','6',(230,900,270,954),1,905,950,(243,914,262,941)),
           ('segment_000','5',(270,943,310,1000),1,948,995,(277,955,301,986)),
           ('segment_007','9',(160,845,205,891),1,849,888,(168,857,187,881)),
           ('segment_010','7',(135,953,200,985),0,190,145,(154,955,180,978))]
    records=[]
    for key,label,rect,axis,begin,end,box in specs:
        p=paths[key];x0,y0,x1,y1=rect
        ids=np.flatnonzero((p[:,0]>=x0)&(p[:,0]<=x1)&(p[:,1]>=y0)&(p[:,1]<=y1))
        a=int(ids[np.argmin(abs(p[ids,axis]-begin))]);b=int(ids[np.argmin(abs(p[ids,axis]-end))])
        if a>b:a,b=b,a
        left,right=p[a],p[b]
        u=left-p[max(0,a-20)];u/=np.linalg.norm(u)
        v=p[min(len(p)-1,b+20)]-right;v/=np.linalg.norm(v)
        chord=np.linalg.norm(right-left);t=np.linspace(0,1,max(100,int(chord*3)))[:,None]
        link=(2*t**3-3*t*t+1)*left+(t**3-2*t*t+t)*u*chord+(-2*t**3+3*t*t)*right+(t**3-t*t)*v*chord
        distances=[]
        for x,y in link:
            if box[0]-2<=x<=box[2]+2 and box[1]-2<=y<=box[3]+2:continue
            ix,iy=int(round(x)),int(round(y));xx=max(0,ix-6);yy=max(0,iy-6)
            ink=np.argwhere(image[yy:iy+7,xx:ix+7]<128)
            distances.append(float(np.min(np.hypot(ink[:,1]+xx-x,ink[:,0]+yy-y))))
        assert max(distances,default=0)<2.0,(label,max(distances))
        paths[key]=np.vstack([p[:a],link,p[b+1:]])
        records.append(dict(component=key,printed_label=label,source_interval=[left.tolist(),right.tolist()],
            rule='C1 interpolation through the printed numeral interval from source-only end positions and tangents.',
            native_ink_distance_max_outside_font_pixels=max(distances,default=0),CFD_used=False))
    return records

def topology(paths,g):
    edges=[];bycell={};intersections=[];closed=[];backtracks=[]
    for key,p in paths.items():
        if np.linalg.norm(p[0]-p[-1])<3:closed.append(key)
        arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
        t=np.linspace(0,arc[-1],max(2,int(arc[-1]/.65)+1))
        q=np.c_[np.interp(t,arc,p[:,0]),np.interp(t,arc,p[:,1])]
        for j in range(len(q)-1):
            a,b=q[j:j+2];idx=len(edges);edges.append((key,j,a,b))
            lo=np.floor(np.minimum(a,b)/3).astype(int);hi=np.floor(np.maximum(a,b)/3).astype(int)
            cells=[(x,y) for x in range(lo[0],hi[0]+1) for y in range(lo[1],hi[1]+1)]
            prior=set(k for cell in cells for k in bycell.get(cell,[]))
            for k in prior:
                name,h,c,d=edges[k]
                if key==name and abs(h-j)<4:continue
                u=b-a;v=d-c;den=cross(u,v)
                if abs(den)<1e-9:continue
                s=cross(c-a,v)/den;t1=cross(c-a,u)/den
                if 1e-6<s<1-1e-6 and 1e-6<t1<1-1e-6:
                    pt=a+s*u
                    if not any(np.linalg.norm(pt-np.array(x['pixel']))<1 for x in intersections):
                        intersections.append(dict(components=[key,name],pixel=pt.tolist()))
            for cell in cells:bycell.setdefault(cell,[]).append(idx)
        for reverse in [False,True]:
            q=p[::-1] if reverse else p;end=q[-1]
            border=g['outlet_shear']*end[1]+g['outlet_intercept']
            if end[0]<border-2:continue
            j=len(q)-1
            while j>0 and q[j-1,0]>border-9:j-=1
            if len(q[j:])>3 and np.any(np.diff(q[j:,0])<-.3):
                backtracks.append(dict(component=key,end=end.tolist()))
    return dict(intersections=intersections,closed_paths=closed,outlet_backtracks=backtracks,
        passed=not intersections and not closed and not backtracks)

def classify(paths,image,g):
    """Published level order on shock-facing arcs; no comparison to CFD."""
    shock_y=[];shock_x=[]
    for y in range(650,len(image)):
        ids=np.flatnonzero(image[y,:375]<128)
        if not len(ids):continue
        lo=hi=int(ids[0])
        while hi+1<375 and image[y,hi+1]<128:hi+=1
        shock_y.append(y);shock_x.append((lo+hi)/2)
    outer=[];other=[];bubble=[]
    for key,p in paths.items():
        endpoints=p[[0,-1]];gap=endpoints[:,0]-np.interp(endpoints[:,1],shock_y,shock_x)
        matches=np.flatnonzero((abs(gap)<12)&(endpoints[:,1]>680))
        if len(matches):
            pt=endpoints[matches[np.argmin(abs(gap[matches]))]]
            outer.append((pt[1],key))
        elif np.max(abs(physical(endpoints,g)[:,1]))<.02:bubble.append(key)
        else:other.append(key)
    assert len(outer)==13 and len(bubble)==1 and len(other)==2,(len(outer),bubble,other)
    mapping={bubble[0]:dict(level=7.5,branch='axis_loop')}
    for j,(_,key) in enumerate(sorted(outer)):
        mapping[key]=dict(level=7.25-j*.25,branch='shock_facing')
    other.sort(key=lambda k:float(physical(paths[k],g)[:,0].min()))
    for key,level in zip(other,[4.75,4.5]):mapping[key]=dict(level=level,branch='inner_return')
    return mapping

def main():
    OUT.mkdir(exist_ok=True)
    definitions=[('Kopriva','results/temperature_kopriva_upper','results/temperature_kopriva_upper/registration.json','results/temperature_kopriva_upper/upper_source_reflected.png'),
        ('Zhong','results/temperature_outlet_recovery','inputs/reference_comparison/zhong1998_wall_centerline_registration.json','inputs/reference_comparison/zhong1998_figure16.png')]
    records={};all_rows=[];all_physical={}
    for name,folder,registration,image_path in definitions:
        z=np.load(R/folder/'reference_vector_segments.npz');paths={k:z[k] for k in z.files}
        g=json.loads((R/registration).read_text(encoding='utf8'))['registration']
        image=np.array(Image.open(R/image_path).convert('L'))
        repairs=([repair_annotation_loop(paths,image)]+smooth_font_splices(paths,image)) if name=='Zhong' else []
        mapping=classify(paths,image,g);check=topology(paths,g)
        native_file=OUT/(name.lower()+'_native_reference_segments.npz')
        np.savez_compressed(native_file,**paths)
        for key,p in paths.items():
            xy=physical(p,g);entry=mapping[key];tag=f"{name}_T{entry['level']:.2f}_{entry['branch']}"
            all_physical[tag]=xy
            for j,(native,point) in enumerate(zip(p,xy)):
                all_rows.append([name,key,entry['level'],entry['branch'],j,*native,*point])
        records[name]=dict(source_folder=folder,registration_file=registration,source_panel='upper' if name=='Kopriva' else 'lower',
            levels=sorted(set(entry['level'] for entry in mapping.values())),source_components=len(paths),
            branch_assignment=mapping,topology=check,independent_geometry_registration=g,
            local_source_repairs=repairs,native_source_file=str(native_file.relative_to(R)),
            base_source_vectors_sha256=hashlib.sha256((R/folder/'reference_vector_segments.npz').read_bytes()).hexdigest(),
            source_vectors_sha256=hashlib.sha256(native_file.read_bytes()).hexdigest())
    # Match only the published temperature level and branch identity. Neither
    # method supplies coordinates, endpoints or fitted shapes to the other.
    signatures=[]
    for name in records:
        signatures.append(sorted((p['level'],p['branch']) for p in records[name]['branch_assignment'].values()))
    assert signatures[0]==signatures[1]
    with (OUT/'reference_curves_common_coordinates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['reference','source_component','T_over_Tinf','branch','point','source_pixel_x','source_pixel_y','x_minus_xn_over_R','y_over_R']);w.writerows(all_rows)
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**all_physical)
    record=dict(status='PASS_DIGITISATION_CROSSCHECK' if all(p['topology']['passed'] for p in records.values()) else 'NEEDS_TOPOLOGY_REVIEW',
        panels=records,same_sixteen_level_branch_identities=True,distinct_temperature_levels=14,
        interpretation='Cross-check of level/branch assignment and source-tracing topology between two published numerical methods; not independent experimental validation.',
        reference_curves_spliced=False,reference_curves_averaged=False,per_curve_alignment=False,
        CFD_field_loaded=False,production_runs_launched=False,paper_replaced=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({name:dict(components=p['source_components'],levels=len(p['levels']),topology=p['topology']) for name,p in records.items()},ensure_ascii=False,indent=2))

if __name__=='__main__':main()
