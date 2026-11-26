"""Source-pixel inspection of the wall-side and shock-side contour ends.

Figure contract: distinguish resolvable reference tracing from merged source ink
and computed grid resolution. All source overlays retain native pixel axes.
Python/matplotlib diagnostic image plates; no field edits or paper replacement.
"""
from pathlib import Path
import sys,json
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import hashlib,csv
sys.path.insert(0,str(R/'revision'))
from crossvalidate_temperature_panels import physical,topology
OUT=R/'results/temperature_local_review'
FIG=R/'figures_new/short_completion'

def inspect():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((R/'results/temperature_outlet_source_review/crossvalidation.json').read_text(encoding='utf8'))
    img=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    for name,roi in [('wall',(115,310,350,600)),('shock',(20,230,145,440))]:
        fig,axs=plt.subplots(2,2,figsize=(9,9),constrained_layout=True)
        for row,reference in enumerate(['Kopriva','Zhong']):
            panel=meta['panels'][reference];paths=np.load(R/panel['native_source_file'])
            x0,x1,y0,y1=roi
            if reference=='Zhong':y0,y1=1280-y1,1280-y0
            for col in range(2):
                ax=axs[row,col];ax.imshow(img,cmap='gray',interpolation='nearest')
                if col:
                    for key in paths.files:
                        p=paths[key];y=1280-p[:,1] if reference=='Kopriva' else p[:,1]
                        ax.plot(p[:,0],y,color='#1597e5',lw=.65)
                        ax.scatter(p[[0,-1],0],y[[0,-1]],s=5,color='#1597e5')
                ax.set(xlim=(x0,x1),ylim=(y1,y0),title=reference+(' original' if col==0 else ' current tracing'))
                ax.set_aspect('equal')
        fig.savefig(FIG/f'temperature_{name}_native_current_review.png',dpi=220);plt.close(fig)
    rows=[]
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration'];paths=np.load(R/panel['native_source_file'])
        for key in paths.files:
            p=paths[key];entry=panel['branch_assignment'][key]
            if entry['branch']!='shock_facing':continue
            ep=p[[0,-1]];j=np.argmin(ep[:,0]);point=ep[j]
            rows.append(dict(reference=name,key=key,level=entry['level'],endpoint=point.tolist()))
    (OUT/'shock_endpoints_before.json').write_text(json.dumps(rows,indent=2),encoding='utf8')
    print('Native wall and shock review plates exported.')

def stroke_width(q,j,image):
    v=q[min(j+8,len(q)-1)]-q[max(0,j-8)];v/=np.linalg.norm(v)
    n=np.array([-v[1],v[0]]);offset=np.arange(-15,15.01,.25)
    p=np.rint(q[j]+offset[:,None]*n).astype(int)
    ink=image[p[:,1],p[:,0]]<128;ids=np.flatnonzero(ink)
    groups=[g for g in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(g)]
    if not groups:return 0.
    nearest=min(groups,key=lambda g:np.min(abs(offset[g])))
    return len(nearest)*.25

def shock_points(image):
    points=[]
    for y in range(656,min(len(image)-5,1270)):
        ids=np.flatnonzero(image[y,:375]<128)
        if not len(ids):continue
        lo=int(ids[0]);hi=lo
        while hi+1<375 and image[y,hi+1]<128:hi+=1
        if hi-lo<=8 and lo<340:points.append([y,(lo+hi)/2])
    return np.array(points)

def local_shock(y,points):
    selected=points[abs(points[:,0]-y)<28]
    assert len(selected)>12
    t=selected[:,0]-y;x=selected[:,1];keep=np.ones(len(x),bool)
    for _ in range(4):
        co=np.polynomial.polynomial.polyfit(t[keep],x[keep],2)
        residual=x-np.polynomial.polynomial.polyval(t,co)
        keep=abs(residual)<1.1
    return float(co[0])

def correct():
    OUT.mkdir(exist_ok=True)
    parent=R/'results/temperature_outlet_source_review/crossvalidation.json'
    meta=json.loads(parent.read_text(encoding='utf8'));native={};records=[]
    source=R/'inputs/reference_comparison/zhong1998_figure16.png'
    image=np.array(Image.open(source).convert('L'))
    for name,panel in meta['panels'].items():
        raw=np.load(R/panel['native_source_file']);paths={k:raw[k].copy() for k in raw.files}
        im=np.array(Image.open(R/'results/temperature_kopriva_upper/upper_source_reflected.png').convert('L')) if name=='Kopriva' else image
        if name=='Kopriva':
            # These old ends entered merged wall ink and curled toward it.
            # Retain only the run with a persistently isolated narrow stroke.
            for key,min_arc,reverse in [('segment_005',12.,False),('segment_006',1.,False),('segment_007',7.5,True)]:
                q=paths[key][::-1] if reverse else paths[key]
                arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
                widths=np.array([stroke_width(q,j,im) for j in range(min(len(q),170))])
                candidates=[j for j in range(len(widths)-16) if arc[j]>=min_arc and np.max(widths[j:j+16])<=4.25]
                assert candidates,key
                cut=candidates[0];assert arc[cut]<65
                paths[key]=q[cut:][::-1] if reverse else q[cut:]
                records.append(dict(reference=name,component=key,kind='remove_merged_wall_tail',
                    level=panel['branch_assignment'][key]['level'],removed_points=cut,removed_arc_pixels=float(arc[cut]),
                    retained_native_start=q[cut].tolist(),following_stroke_width_max_pixels=float(np.max(widths[cut:cut+16])),
                    rule='Stop at independently separable source stroke; do not continue through merged wall ink.',CFD_used=False))
        boundary=shock_points(im)
        for key,entry in panel['branch_assignment'].items():
            if entry['branch']!='shock_facing':continue
            p=paths[key];rev=p[0,0]>p[-1,0];q=p[::-1] if rev else p
            # A local source tangent crosses the known thick shock junction.
            # No registration to the computed shock is performed.
            arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
            end=min(len(q)-1,int(np.searchsorted(arc,7)))
            v=q[0]-q[end];v/=np.linalg.norm(v);assert v[0]<0
            def residual(s):
                pt=q[0]+s*v
                return pt[0]-local_shock(pt[1],boundary)
            if residual(0)<.2:continue
            assert residual(19)<0,(name,key,residual(19))
            lo,hi=0.,19.
            for _ in range(40):
                mid=(lo+hi)/2
                if residual(mid)>0:lo=mid
                else:hi=mid
            length=(lo+hi)/2;target=q[0]+length*v
            extension=np.linspace(target,q[0],max(4,int(length*4)+1))
            # Check extension lies within native junction ink (scan tolerance).
            distances=[]
            for x,y in extension:
                ix,iy=int(round(x)),int(round(y));xx=max(0,ix-4);yy=max(0,iy-4)
                ink=np.argwhere(im[yy:iy+5,xx:ix+5]<128)
                distances.append(float(np.min(np.hypot(ink[:,1]+xx-x,ink[:,0]+yy-y))))
            assert max(distances)<2.1,(name,key,max(distances))
            joined=np.vstack([extension[:-1],q]);paths[key]=joined[::-1] if rev else joined
            records.append(dict(reference=name,component=key,kind='source_shock_junction_completion',level=entry['level'],
                length_pixels=float(length),native_target=target.tolist(),source_ink_distance_max_pixels=max(distances),
                rule='Continue only the local source tangent through its shock junction; computed shock unused.',CFD_used=False))
        check=topology(paths,panel['independent_geometry_registration']);assert check['passed'],check
        f=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(f,**paths)
        panel.update(native_source_file=str(f.relative_to(R)),parent_native_source_file=str(raw.fid.name) if raw.fid else '',
            source_vectors_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),topology=check)
        native[name]=paths
    common={}
    for name,paths in native.items():
        p=meta['panels'][name]
        for key,q in paths.items():
            e=p['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(q,p['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R'])
        for name,paths in native.items():
            p=meta['panels'][name]
            for key,q in paths.items():
                e=p['branch_assignment'][key];xy=physical(q,p['independent_geometry_registration'])
                w.writerows([name,key,e['level'],e['branch'],j,*a,*b] for j,(a,b) in enumerate(zip(q,xy)))
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',local_wall_and_shock_repairs=records,
        parent_crossvalidation=str(parent.relative_to(R)),paper_replaced=False,CFD_values_modified=False)
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(records,ensure_ascii=False,indent=2))
    diagnostic(meta,native,image)

def diagnostic(meta,native,image):
    for name,roi in [('wall',(155,250,435,505)),('shock',(48,162,290,405))]:
        fig,axs=plt.subplots(2,2,figsize=(9,8),constrained_layout=True)
        for row,reference in enumerate(['Kopriva','Zhong']):
            x0,x1,y0,y1=roi
            if reference=='Zhong':
                if name=='wall':x0,x1,y0,y1=140,230,780,855
                else:x0,x1,y0,y1=48,162,870,990
            for col in range(2):
                ax=axs[row,col];ax.imshow(image,cmap='gray',interpolation='nearest')
                if col:
                    for key,p in native[reference].items():
                        y=1280-p[:,1] if reference=='Kopriva' else p[:,1]
                        ax.plot(p[:,0],y,color='#1597e5',lw=.75)
                ax.set(xlim=(x0,x1),ylim=(y1,y0),title=reference+(' original' if col==0 else ' corrected tracing'))
                ax.set_aspect('equal')
        fig.savefig(FIG/f'temperature_{name}_native_corrected_review.png',dpi=240);plt.close(fig)

if __name__=='__main__':
    inspect();correct()
