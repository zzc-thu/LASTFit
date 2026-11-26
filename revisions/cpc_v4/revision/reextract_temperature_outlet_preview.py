"""Source-only re-audit; writes candidates without replacing manuscript assets.

Corrects wall-stroke exclusion and the oversized outlet glyph mask.  No computed
temperature field is loaded. Geometry is the previously verified global source
registration, not fitted to the CFD curves.
"""
from pathlib import Path
import sys, json, hashlib
R = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R/'revision'))
import extract_temperature_full_reference as original

def extend_visible_outlet_ink(paths, image, boxes):
    """Follow unique, narrow native black runs; stop at ambiguous merged ink."""
    import numpy as np
    ink=image<128
    for x0,y0,x1,y1 in boxes: ink[y0:y1,x0:x1]=False
    details=[]; result=[]
    for index,path in enumerate(paths):
        p=path.copy()
        for reverse in [False,True]:
            q=p[::-1] if reverse else p
            point=q[-1]
            if not (point[0]>320 and point[1]>890): continue
            local=q[max(0,len(q)-35):]
            step=point-local[0]
            if step[0]<1: continue
            slope=float(step[1]/step[0]); tail=[]; prev=point.copy()
            for x in range(int(np.floor(point[0]))+1,348):
                ids=np.flatnonzero(ink[:,x]); runs=np.split(ids,np.flatnonzero(np.diff(ids)>1)+1)
                predicted=prev[1]+slope*(x-prev[0])
                candidates=[run for run in runs if len(run) and len(run)<=8 and abs(run.mean()-predicted)<4]
                if len(candidates)!=1: break
                y=float(candidates[0].mean())
                tail.append([float(x),y]); slope=.55*slope+.45*(y-prev[1])/(x-prev[0]); prev=np.array([x,y])
            if tail:
                new=np.vstack([q,np.array(tail)])
                # At most a few raster columns, not a geometry-ray extension.
                p=new[::-1] if reverse else new
                details.append(dict(segment=index,source_start=point.tolist(),native_run_centres=tail,
                    stopped_at='first merged, wide or nonunique ink run',computed_field_used=False))
        result.append(p)
    return result,details

def main():
    source = R/'revision/extract_temperature_full_reference.py'
    text = source.read_text(encoding='utf-8')
    text = text.replace('import sys,json,csv,hashlib',
        'import sys,json,csv,hashlib\nfrom reextract_temperature_outlet_preview import extend_visible_outlet_ink')
    text = text.replace("zhong1998_lower_geometry_registration.json", "zhong1998_wall_centerline_registration.json")
    text = text.replace("uy=(registration['flow_axis_pixel_y']-yy)/registration['y_pixels_per_radius']",
        "uy=(registration['flow_axis_pixel_y']+registration['flow_axis_slope']*(xx-registration['flow_axis_pixel_x_reference'])-yy)/registration['y_pixels_per_radius']")
    # 3.4 source pixels: measured half wall stroke 2.26px plus 1.01px
    # maximum independently fitted wall-centre residual, rounded upwards.
    text = text.replace('np.hypot(ux,uy)>1.018', 'np.hypot(ux,uy)>1+3.4/registration[\'y_pixels_per_radius\']')
    text = text.replace('(331,907,348,931)', '(332,916,347,930)')
    # Here adjacent native strokes and the printed annotation have merged.
    # The skeleton follows the edge of that lump and produces false hooks.
    # Keep the resolvable approaching branches, but no join through this box.
    text = text.replace('(332,916,347,930)]', '(332,916,347,930),(305,877,321,891)]')
    text = text.replace("outlet_slope*pt[1]+outlet_intercept-1.5", "outlet_slope*pt[1]+outlet_intercept")
    # A tangent ray cannot resolve a curve entering a thick outlet frame.
    # Trace native ink below instead; do not extrapolate across white pixels.
    text = text.replace("if v[0]>.15 and 0<outlet-pt[0]<13:", "if False: # outlet rays withdrawn in this source re-audit")
    text = text.replace("results/temperature_comparison_full", "results/temperature_outlet_reaudit")
    text = text.replace("smoothed=[smooth_stitched_path(p,glyph_boxes) for p in curves]",
        "curves, native_outlet_details=extend_visible_outlet_ink(curves,im,glyph_boxes)\n smoothed=[smooth_stitched_path(p,glyph_boxes) for p in curves]")
    text = text.replace("boundary_junction_closures=closure_details,rejected_ink_pockets=rejected,",
        "boundary_junction_closures=closure_details,native_outlet_extensions=native_outlet_details,rejected_ink_pockets=rejected,")
    # Do not place unconstrained spline coefficients in annotation holes.
    # The Hermite bridges already use source-only end tangents. Give their
    # samples weight in the final smoothing, instead of zeroing whole boxes.
    text = text.replace("co=np.linalg.lstsq(np.vstack([b[keep],.18*reg]),np.vstack([points[keep],np.zeros((len(reg),2))]),rcond=None)[0]",
        "co=np.linalg.lstsq(np.vstack([b,1.2*reg]),np.vstack([points,np.zeros((len(reg),2))]),rcond=None)[0]")
    # Robust local source tangents, rather than 6-pixel raster staircases.
    text = text.replace("v=pt-q[min(6,len(q)-1)];v/=np.linalg.norm(v)",
        "local=q[:min(35,len(q))]; tt=np.r_[0,np.cumsum(np.linalg.norm(np.diff(local,axis=0),axis=1))]; coeff=np.polynomial.polynomial.polyfit(tt,local,2); v=-coeff[1]; v/=np.linalg.norm(v)")
    # This is an auditable derivative of the frozen extractor; writing a copy
    # ensures the candidate can be reproduced without dynamic patching later.
    derived=R/'revision/extract_temperature_outlet_candidate.py'
    derived.write_text(text,encoding='utf-8')
    scope={'__file__':str(derived),'__name__':'candidate_extractor',
           'extend_visible_outlet_ink':extend_visible_outlet_ink}
    exec(compile(text,str(derived),'exec'),scope)
    scope['run']()
    out=R/'results/temperature_outlet_reaudit'
    record=json.loads((out/'extraction_manifest.json').read_text(encoding='utf-8'))
    record.update(parent_script_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        changes=['Exclude solid-wall ink using current source-only centreline registration and 3.4px wall envelope.',
                 'Tighten outlet glyph 2 mask from y907:931 to y916:930 to retain the source U branch.',
                 'Withdraw outlet tangent rays; extend only along unique narrow native ink runs.',
                 'Leave the merged source junction x305:321,y877:891 untraced; do not interpret its skeleton as an isotherm.',
                 'Fit local annotation tangents over 35 source samples and retain bridge weights in final source smoothing.'],
        computed_field_used=False, manuscript_replaced=False,
        registration_file='inputs/reference_comparison/zhong1998_wall_centerline_registration.json')
    record['source_merged_junctions_excluded']=[record['source_annotations_excluded'].pop()]
    (out/'extraction_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')

if __name__=='__main__': main()
