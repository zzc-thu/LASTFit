"""Independent contour-geometry audit; never compares against CFD values."""
from pathlib import Path
import sys,json,math
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=R/'results/temperature_kopriva_upper'
f=np.load(out/'reference_vector_segments.npz')
reg=json.loads((out/'registration.json').read_text(encoding='utf8'))['registration']
edges=[];bycell={};intersections=[]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
for key in f:
    p=f[key];arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    t=np.linspace(0,arc[-1],max(2,int(arc[-1]/.6)+1))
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
                if any(np.linalg.norm(pt-np.array(x['pixel']))<1 for x in intersections):continue
                intersections.append(dict(kind='self_crossing' if key==name else 'between_components',
                    components=[key,name],pixel=pt.tolist()))
        for cell in cells:bycell.setdefault(cell,[]).append(idx)
closed=[];return_failures=[]
for key in f:
    p=f[key]
    if np.linalg.norm(p[0]-p[-1])<3:closed.append(key)
    # In the outlet strip all four upper return tails must remain separate,
    # with monotonically advancing x; a frame-induced loop reverses x here.
    for start in [False,True]:
        q=p[::-1] if start else p
        if q[-1,0]<350 or not 870<q[-1,1]<895:continue
        # Examine only the contiguous terminal strip, not both sides of the
        # physical U turn or disconnected visits to the same bounding box.
        j=len(q)-1
        while j>0 and q[j-1,0]>332 and 870<q[j-1,1]<895:j-=1
        selected=q[j:]
        if len(selected)>3 and np.any(np.diff(selected[:,0])<-.25):
            return_failures.append(dict(component=key,reason='Backtracking outlet upper return'))
record=dict(status='PASS_TOPOLOGY_CHECKS' if not intersections and not closed and not return_failures else 'NEEDS_REVIEW',
    intersections=intersections,closed_paths=closed,outlet_upper_tail_failures=return_failures,
    source_components=len(f.files),calculated_field_used=False,
    scope='Checks line topology and false frame loops. It does not certify every uncertain source stroke or numerical agreement.')
(out/'topology_checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(record,ensure_ascii=False,indent=2))

# Same native pixel window as the reported frame loop; the source is mirrored
# only to share the downstream plotting orientation, not otherwise edited.
im=np.array(Image.open(out/'upper_source_reflected.png').convert('L'))
fig,axs=plt.subplots(1,2,figsize=(8.4,3.0),constrained_layout=True)
for index,ax in enumerate(axs):
    ax.imshow(im,cmap='gray',interpolation='nearest')
    if index:
        for key in f:
            p=f[key];ax.plot(p[:,0],p[:,1],color='#ef463b',lw=1.1)
    ax.set_xlim(322,361);ax.set_ylim(893,870);ax.set_aspect('equal')
    ax.set_title('Original source' if not index else 'Revised tracing',fontsize=10)
    ax.set_xticks([]);ax.set_yticks([])
fig.savefig(R/'figures_new/short_completion/kopriva_outlet_tracing_check.png',dpi=220)
plt.close(fig)
