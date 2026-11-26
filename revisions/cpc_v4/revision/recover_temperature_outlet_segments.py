"""Recover source-visible outlet tails without loading the calculated field.

Figure contract: qualitative comparison at the same fourteen temperature levels
and one fixed source geometry registration. Recover discarded native ink, retain
unreadable gaps, export source overlays and an editable PNG/PDF/SVG comparison.
Python is the established backend. No target-curve alignment is permitted.
"""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import extract_temperature_full_reference as helpers
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

OUT=R/'results/temperature_outlet_recovery'
BASE=R/'results/temperature_outlet_reaudit/reference_vector_segments.npz'
SOURCE=R/'inputs/reference_comparison/zhong1998_figure16.png'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def source_c1_join(q,curve,index):
    """Smooth a measured-curve junction using its own endpoint tangents."""
    distance=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
    j=max(1,int(np.searchsorted(distance,max(0,distance[index]-5.0))))
    right=min(len(curve)-2,int(np.searchsorted(curve[:,0],curve[0,0]+4)))
    if right<2:return np.vstack([q[:index],curve])
    a,b=q[j],curve[right]
    u=a-q[max(0,j-10)];u/=np.linalg.norm(u)
    v=curve[right+1]-curve[max(0,right-1)];v/=np.linalg.norm(v)
    length=np.linalg.norm(b-a);t=np.linspace(0,1,80)[:,None]
    bridge=(2*t**3-3*t*t+1)*a+(t**3-2*t*t+t)*(u*length)+(-2*t**3+3*t*t)*b+(t**3-t*t)*(v*length)
    return np.vstack([q[:j],bridge,curve[right+1:]])

def complete_digit2_tail(paths,ink,registration):
    """Continue the last clean incoming stroke beneath the printed digit 2.

    The glyph's round top/baseline is not sampled. The endpoint is where the
    independently fitted source outlet meets the locally measured tangent.
    This is a source-only occlusion extension, not a measured contour endpoint.
    """
    centres=[]
    for x in range(326,330):
        runs=[q for q in black_runs(ink,x) if q[0]>=903 and q[-1]<=914]
        assert len(runs)==1
        centres.append([float(x),float(runs[0].mean())])
    centres=np.array(centres);co=np.polynomial.polynomial.polyfit(centres[:,0]-329,centres[:,1],1)
    y0,slope=float(co[0]),float(co[1]);x0=329.
    m,b=registration['outlet_shear'],registration['outlet_intercept']
    end=(m*(y0-slope*x0)+b)/(1-m*slope)
    x=np.linspace(x0,end,100);curve=np.c_[x,y0+slope*(x-x0)]
    q=paths['segment_012'][::-1]
    j=int(np.argmin(np.linalg.norm(q-curve[0],axis=1)))
    assert np.linalg.norm(q[j]-curve[0])<2.5
    paths['segment_012']=source_c1_join(q,curve,j)[::-1]
    return dict(branch='4.50_lower_return_under_digit_2',native_clean_centres=centres.tolist(),
        rule='Measured local tangent continued beneath the numeral to the fixed source outlet; a reconstructed segment, not a directly measured endpoint.',
        slope_dy_dx=slope,estimated_outlet=[float(end),float(curve[-1,1])],
        numeral_box=[330,909,347,931],computed_field_used=False)

def black_runs(ink,x):
    ids=np.flatnonzero(ink[:,x])
    return [q for q in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1) if len(q)]

def recover(ink,anchors,start,end,edge,max_width=14):
    """Centres of isolated runs, or half-stroke inset from a visible edge.

    Anchors are native-source locations, used only to identify the stroke among
    several nearby ones. All returned coordinates are measured from the image.
    The median half-width is measured independently in isolated native runs.
    """
    anchor=np.array(anchors,float); widths=[]
    for x,y in anchors:
        for run in black_runs(ink,int(x)):
            if len(run)<=6 and abs(run.mean()-y)<1:widths.append((len(run)-1)/2)
    half_width=float(np.median(widths)) if widths else 2.
    rows=[]
    for x in range(start,end+1):
        expected=float(np.interp(x,anchor[:,0],anchor[:,1])); options=[]
        for run in black_runs(ink,x):
            lo,hi=int(run[0]),int(run[-1]); width=len(run)
            if hi<expected-4 or lo>expected+4 or width>max_width:continue
            if width<=6 or (edge=='centre' and width<=8):
                y=float(run.mean()); mode='isolated_native_run_centre'
            elif edge in ['top','bottom']:
                y=lo+half_width if edge=='top' else hi-half_width
                mode='visible_native_'+edge+'_edge_plus_measured_half_stroke'
            else:continue
            if abs(y-expected)<=2.1:options.append((abs(y-expected),y,mode,lo,hi))
        options.sort()
        if options and (len(options)==1 or options[1][0]-options[0][0]>1.0):
            _,y,mode,lo,hi=options[0]
            rows.append(dict(x=x,y=y,kind=mode,run_y0=lo,run_y1=hi,half_stroke=half_width))
        else: rows.append(dict(x=x,y=None,kind='unresolved_merged_ink'))
    return rows

def smooth_recovered_run(rows,all_rows):
    """One source-only smooth representation on both sides of short gaps.

    Edge-inferred centres carry half the weight of isolated stroke centres.
    A gap remains undrawn even though the same polynomial represents its two
    sides. Avoid high-order oscillations that merely copy pixel staircases.
    """
    samples=[r for r in all_rows if r['y'] is not None]
    p=np.array([[r['x'],r['y']] for r in samples],float)
    if len(p)<4:return np.array([[r['x'],r['y']] for r in rows],float)
    scale=p[-1,0]-p[0,0];t=(p[:,0]-p[0,0])/scale
    weights=np.array([1 if r['kind']=='isolated_native_run_centre' else .5 for r in samples])
    for degree in [2,3]:
        co=np.polynomial.polynomial.polyfit(t,p[:,1],min(degree,len(p)-1),w=weights)
        error=np.abs(np.polynomial.polynomial.polyval(t,co)-p[:,1])
        if error.max()<2.2:
            x=np.linspace(rows[0]['x'],rows[-1]['x'],max(2,int((rows[-1]['x']-rows[0]['x'])*3)+1))
            return np.c_[x,np.polynomial.polynomial.polyval((x-p[0,0])/scale,co)]
    return helpers.vector_centreline(np.array([[r['x'],r['y']] for r in rows],float))

def main():
    OUT.mkdir(exist_ok=True)
    im=np.array(Image.open(SOURCE).convert('L'));ink=im<128
    old=np.load(BASE);paths={key:old[key].copy() for key in old.files}
    # Read directly from isolated original strokes on both sides of each
    # contact. These are pixel coordinates, not CFD coordinates or contours.
    specs=[
      dict(name='5.25_upper_return',key='segment_000',reverse=True,start=280,end=340,edge='bottom',
           anchors=[(280,867.5),(292,869.5),(306,872.5),(322,874.5),(338,875.5)]),
      dict(name='5.00_upper_return',key='segment_002',reverse=True,start=292,end=340,edge='top',
           anchors=[(292,876.5),(308,879),(320,880),(334,881.5),(338,881.5)]),
      dict(name='4.75_upper_return',key='segment_014',reverse=True,start=300,end=340,edge='bottom',
           anchors=[(300,886),(308,886),(320,885.5),(332,886.5),(338,886.5)]),
      dict(name='4.75_lower_return',key='segment_014',reverse=False,start=329,end=340,edge='centre',
           anchors=[(329,932),(332,937),(336,941.5),(340,946.5)])]
    all_rows=[];changes=[];extra={}
    for spec in specs:
        rows=recover(ink,spec['anchors'],spec['start'],spec['end'],spec['edge'],spec.get('max_width',14))
        if spec['name'] in ['5.00_upper_return','4.75_upper_return']:
            for row in rows:
                if 305<=row['x']<=321:
                    row['y']=None;row['kind']='printed_outlet_numeral_occlusion'
        for row in rows:row['branch']=spec['name']
        all_rows.extend(rows)
        chunks=[];chunk=[]
        for row in rows:
            if row['y'] is None:
                if chunk:chunks.append(chunk);chunk=[]
            else:chunk.append(row)
        if chunk:chunks.append(chunk)
        chunks=[q for q in chunks if len(q)>=2]
        # User requests local interpolation across the outlet numerals and
        # the short ink contacts. Use only source centres on the two sides.
        curves=[smooth_recovered_run([chunks[0][0],chunks[-1][-1]],rows)]
        base=paths[spec['key']];q=base[::-1] if spec['reverse'] else base
        target=curves[0][0]
        # Search only the existing last branch, not the other side of its U.
        ids=np.flatnonzero(np.linalg.norm(q-target,axis=1)<3)
        if not len(ids):raise RuntimeError((spec['name'],'No source-supported join',target))
        j=int(ids[np.argmin(np.linalg.norm(q[ids]-target,axis=1))])
        assert np.linalg.norm(q[j]-target)<2.2
        new=source_c1_join(q,curves[0],j)
        paths[spec['key']]=new[::-1] if spec['reverse'] else new
        for index,curve in enumerate(curves[1:]):extra[spec['name']+f'_visible_tail_{index}']=curve
        changes.append(dict(**spec,measured_columns=sum(r['y'] is not None for r in rows),
            isolated_columns=sum(r['kind']=='isolated_native_run_centre' for r in rows),
            visible_edge_columns=sum('visible_native_' in r['kind'] for r in rows),
            interpolated_columns=[r['x'] for r in rows if r['y'] is None],pieces=len(curves)))
    paths.update(extra)
    registration=json.loads((R/'inputs/reference_comparison/zhong1998_wall_centerline_registration.json').read_text(encoding='utf8'))['registration']
    digit2_extension=complete_digit2_tail(paths,ink,registration)
    np.savez_compressed(OUT/'reference_vector_segments.npz',**paths)
    with (OUT/'recovered_source_columns.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['branch','x','y','kind','run_y0','run_y1','half_stroke']);w.writeheader();w.writerows(all_rows)
    with (OUT/'reference_vector_segments.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['segment','point','pixel_x','pixel_y'])
        for key,p in paths.items():w.writerows((key,j,*xy) for j,xy in enumerate(p))
    for name,xlim,ylim,size in [('source_outlet_overlay',(234,348),(956,850),(7.0,6.2)),
                                ('source_full_overlay',(-3,350),(1265,635),(4.4,7.8))]:
        fig,ax=plt.subplots(figsize=size);ax.imshow(im,cmap='gray',interpolation='nearest')
        for p in paths.values():ax.plot(p[:,0],p[:,1],color='#da3027',lw=.75)
        ax.set_xlim(*xlim);ax.set_ylim(*ylim);ax.set_aspect('equal');fig.tight_layout()
        fig.savefig(OUT/(name+'.png'),dpi=200);plt.close(fig)
    manifest=dict(status='AWAITING_SOURCE_OVERLAY_QA',source_sha256=sha(SOURCE),base_sha256=sha(BASE),
        source='Zhong (1998), Figure16 lower numerical half',branches=changes,
        readout_rule='Native isolated run centres or visible-edge centres; source-only low-order interpolation across printed numerals and short ink contacts. Numeral 2 tail extended from its last clean tangent to the fixed source outlet.',
        source_annotations_excluded=json.loads((BASE.parent/'extraction_manifest.json').read_text(encoding='utf8'))['source_annotations_excluded'],
        source_components=len(paths),outlet_tangent_rays=False,computed_field_loaded=False,
        per_curve_alignment=False,global_registration_changed=False,paper_replaced=False,
        production_runs_launched=False,digit_2_reconstructed_tail=digit2_extension,
        source_numeral_exclusion_boxes=[[305,877,322,892],[330,909,347,931]],
        reconstructed_segments_are_not_direct_measurements=True,
        user_requested_local_interpolation=True)
    (OUT/'extraction_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(changes,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
