from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
a=np.load(R/'results/pointwise_short/plot_curves.npz')
out=R/'results/reference_comparison_details';out.mkdir(exist_ok=True)
def stats(x,e,ref):
    k=int(np.argmax(abs(e)))
    return dict(N=len(e),x_min=float(x.min()),x_max=float(x.max()),MAE=float(np.mean(abs(e))),RMS=float(np.sqrt(np.mean(e**2))),
                max_abs_difference=float(abs(e[k])),max_difference_coordinate=float(x[k]),signed_max_difference=float(e[k]),
                reference_range=float(np.ptp(ref)),RRE_percent=float(100*np.sqrt(np.mean(e**2))/np.ptp(ref)))
p=a['cyl_span.dat'];r=a['cyl_Zhong.dat']
p=p[np.argsort(p[:,0])];r=r[(r[:,0]>=p[:,0].min())&(r[:,0]<=p[:,0].max())]
pc=np.interp(r[:,0],p[:,0],p[:,1]);e=pc-r[:,1]
cyl=stats(r[:,0],e,r[:,1]);cyl['reference']='Existing 47-point numerical Zhong curve, NOT newly digitized experimental points'
with (out/'cylinder_reference_point_differences.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['theta_deg','present_Cp_interpolated','Zhong_numeric_Cp','present_minus_reference']);w.writerows(zip(r[:,0],pc,r[:,1],e))
arrays={name:a['cone_'+name] for name in ['windward_present','leeward_present','windward_reference','leeward_reference']}
arrays={k:v[np.argsort(v[:,0])] for k,v in arrays.items()}
lo=max(v[:,0].min() for v in arrays.values());hi=min(v[:,0].max() for v in arrays.values())
s=arrays['windward_reference'][:,0];s=np.unique(s[(s>=lo)&(s<=hi)])
curves={k:np.interp(s,v[:,0],v[:,1]) for k,v in arrays.items()}
dp=curves['windward_present']-curves['leeward_present']
dr=curves['windward_reference']-curves['leeward_reference']
cone=stats(s,dp-dr,dr)
cone.update(definition='windward minus leeward, pressure scaled by p_infty',coordinate='s/r_n',
 grid='Common existing windward-reference stations inside overlap of all four source curves; no extrapolation',
 caveat='Differencing digitized curves amplifies digitization/interpolation discrepancies; no experimental uncertainty is assigned.')
np.savez_compressed(out/'reference_difference_curves.npz',cone_s=s,cone_present_difference=dp,cone_reference_difference=dr,cone_error=dp-dr,
 cylinder_theta=r[:,0],cylinder_reference_difference=e)
with (out/'cone_windward_minus_leeward.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['s_over_rn','present_wind_minus_lee','Li_wind_minus_lee','difference_error']);w.writerows(zip(s,dp,dr,dp-dr))
meta=dict(cylinder=cyl,cone_asymmetry=cone,source_npz_sha256=hashlib.sha256((R/'results/pointwise_short/plot_curves.npz').read_bytes()).hexdigest(),
          old_pressure_data_or_original_error_tables_modified=False,new_experimental_error_analysis=False,production_flows_recomputed=False)
(out/'analysis.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
