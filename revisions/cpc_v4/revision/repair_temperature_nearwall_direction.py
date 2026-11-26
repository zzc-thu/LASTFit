"""Repair unsupported vertical fan-in using a source-derived direction cone.

Only the four obscured Zhong ends are reconstructed. The upper published
panel supplies a broad tangent guide at the same temperature; no upper-panel
coordinates or computed solution are copied into the lower reference data.
These covered intervals remain explicitly identified as reconstructions.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
from PIL import Image
import complete_temperature_nearwall as h
from crossvalidate_temperature_panels import physical,topology
BASE=R/'results/temperature_nearwall_complete'
OUT=R/'results/temperature_nearwall_direction'

def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))
    original=json.loads((R/'results/temperature_transition_review/crossvalidation.json').read_text(encoding='utf8'))
    sets={name:{k:z[k].copy() for k in z.files} for name,p in meta['panels'].items() for z in [np.load(R/p['native_source_file'])]}
    lower=meta['panels']['Zhong'];g=lower['independent_geometry_registration']
    upper=meta['panels']['Kopriva'];blue=sets['Kopriva'];image=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    native_original=np.load(R/original['panels']['Zhong']['native_source_file'])
    A=np.array([[1,-g['outlet_shear']],[g['flow_axis_slope'],-1.]])
    repairs=[];neighbour=None
    for key,e in lower['branch_assignment'].items():
        if e['branch']!='shock_facing' or not 5.5<=e['level']<=7.25:continue
        prior=next(r for r in meta['nearwall_completion_repairs'] if r['reference']=='Zhong' and r['component']==key)
        old=sets['Zhong'][key];reverse=prior['reverse'];qold=old[::-1] if reverse else old
        if e['level'] not in [6.75,6.5,6.25,6.]:
            neighbour=qold[qold[:,1]<=prior['fit']['source_join'][1]+1e-8]
            continue
        bkey=next(k for k,p in upper['branch_assignment'].items() if p['level']==e['level'] and p['branch']=='shock_facing')
        bxy=physical(blue[bkey],upper['independent_geometry_registration'])
        radius=np.hypot(bxy[[0,-1],0]-1,bxy[[0,-1],1]);bxy=bxy[::-1] if np.argmin(radius)==1 else bxy
        arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(bxy,axis=0),axis=1))]
        bi=int(np.searchsorted(arc,.035));v=bxy[bi]-bxy[0]
        vn=np.linalg.solve(A,np.array([g['x_pixels_per_radius']*v[0],g['y_pixels_per_radius']*v[1]]))
        guide=float(vn[0]/vn[1]);assert .1<guide<1.5
        q=native_original[key][::-1] if reverse else native_original[key]
        span=prior['fit']['source_y_fit_span'];new,check=h.refit(q,image,g,h.GLYPHS['Zhong'],e['level'],'Zhong',span=span,neighbour=neighbour,head_slope_guide=guide)
        sets['Zhong'][key]=new[::-1] if reverse else new
        neighbour=new[new[:,1]<=check['source_join'][1]+1e-8]
        check.update(source_y_fit_span=span,direction_guide_reference='upper published Kopriva panel, same level; direction only',
            direction_guide_source_physical_interval=bxy[[0,bi]].tolist(),source_coordinates_copied=False,computed_coordinates_used=False)
        repairs.append(dict(reference='Zhong',component=key,level=e['level'],reverse=reverse,fit=check))
        print(e['level'],'guide',guide,'native slope',check['min_dx_dy'],'centre error',check['source_centre_max_pixels'],flush=True)
    common={}
    for name,paths in sets.items():
        panel=meta['panels'][name];check=topology(paths,panel['independent_geometry_registration']);assert check['passed'],(name,check)
        path=OUT/(name.lower()+'_native_reference_segments.npz');np.savez_compressed(path,**paths)
        panel.update(native_source_file=str(path.relative_to(R)),source_vectors_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),topology=check)
        for key,p in paths.items():
            e=panel['branch_assignment'][key];common[f"{name}_T{e['level']:.2f}_{e['branch']}"]=physical(p,panel['independent_geometry_registration'])
    np.savez_compressed(OUT/'reference_curves_common_coordinates.npz',**common)
    with (OUT/'reference_curves_common_coordinates.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['reference','component','level','branch','point','native_x','native_y','x_over_R','y_over_R','support_kind'])
        for name,paths in sets.items():
            panel=meta['panels'][name]
            for key,p in paths.items():
                e=panel['branch_assignment'][key];xy=physical(p,panel['independent_geometry_registration'])
                repair=next((r for r in repairs if r['reference']==name and r['component']==key),None)
                for j,(a,b) in enumerate(zip(p,xy)):
                    support='parent_source_trace'
                    if repair is not None and a[1]<=repair['fit']['source_join'][1]:
                        support='source_centre_fit'
                        if a[1]<repair['fit']['old_native_end'][1] or any(x0-1<=a[0]<=x1+1 and y0-1<=a[1]<=y1+1 for x0,y0,x1,y1 in h.GLYPHS[name]):support='obscured_source_direction_reconstruction'
                    w.writerow([name,key,e['level'],e['branch'],j,*a,*b,support])
    meta.update(status='PASS_DIGITISATION_CROSSCHECK',directional_nearwall_repairs=repairs,
        parent_crossvalidation=str((BASE/'crossvalidation.json').relative_to(R)),
        vertical_fan_in_reconstruction_superseded=True,paper_replaced=False)
    for old in meta['nearwall_completion_repairs']:
        if old['reference']=='Zhong' and old['level'] in [6.75,6.5,6.25,6.]:old['superseded_by']='directional_nearwall_repairs'
    (OUT/'crossvalidation.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    h.BASE=BASE;h.FIG=R/'figures_new/short_completion'
    # Dedicated before/after plate, retaining the unwarped source background.
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,3,figsize=(11,5.5),constrained_layout=True)
    old=np.load(R/json.loads((BASE/'crossvalidation.json').read_text(encoding='utf8'))['panels']['Zhong']['native_source_file'])
    for col,ax in enumerate(axs):
        ax.imshow(image,cmap='gray',interpolation='nearest')
        if col:
            paths=old if col==1 else sets['Zhong']
            for p in paths.values():ax.plot(p[:,0],p[:,1],color='#e99b31' if col==1 else '#169ce2',lw=.8)
        ax.set(xlim=(125,207),ylim=(850,755),title=['Original','Previous fan-in','Revised source direction'][col]);ax.set_aspect('equal')
    fig.savefig(h.FIG/'temperature_nearwall_direction_source_check.png',dpi=230);plt.close(fig)

if __name__=='__main__':main()
