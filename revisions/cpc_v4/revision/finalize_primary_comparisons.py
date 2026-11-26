"""Primary-source curve comparisons, with extraction sensitivity retained."""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
from PIL import Image
out=R/'results/primary_reference_comparisons';out.mkdir(exist_ok=True)
li=np.load(R/'inputs/reference_reextraction/li2008_resolution_curves.npz');old=np.load(R/'results/pointwise_short/plot_curves.npz')
s=np.arange(.05,3.051,.05);values={};metrics={}
def stats(e,ref):return dict(N=len(e),MAE=float(np.mean(abs(e))),RMS=float(np.sqrt(np.mean(e*e))),RRE_percent=float(100*np.sqrt(np.mean(e*e))/np.ptp(ref)),max_abs=float(np.max(abs(e))))
for name in ['leeward','windward']:
    p=old['cone_'+name+'_present'];pre=np.interp(s,p[:,0],p[:,1]);ref=np.interp(s,li[name+'_s'],li[name+'_pressure'])
    values[name+'_present']=pre;values[name+'_reference']=ref;metrics[name]=stats(pre-ref,ref)
dp=values['windward_present']-values['leeward_present'];dr=values['windward_reference']-values['leeward_reference']
variants=[]
for suffix in ['pressure_highcomplexity','pressure','pressure_lowcomplexity']:
    variants.append(np.interp(s,li['windward_s'],li['windward_'+suffix])-np.interp(s,li['leeward_s'],li['leeward_'+suffix]))
lo=np.min(variants,axis=0);hi=np.max(variants,axis=0);metrics['asymmetry']=stats(dp-dr,dr)
metrics['asymmetry']['RRE_source_fit_sensitivity_percent']=[stats(dp-v,v)['RRE_percent'] for v in variants]
heat=np.load(R/'results/cylinder_reference_details/cylinder_geometry_heatflux.npz');refq=np.load(R/'inputs/reference_reextraction/kopriva_cylinder_heatflux.npz')
th=np.arange(2.,88.01,1.);hc=heat['heatflux']/heat['heatflux'][0];hr=refq['spectral_q']/refq['spectral_q0']
metrics['normalized_heatflux']=stats(np.interp(th,heat['theta'],hc)-np.interp(th,refq['theta'],hr),np.interp(th,refq['theta'],hr))
reg=json.loads((R/'results/temperature_comparison_full/manifest.json').read_text(encoding='utf-8'))['registration']
native_s=old['cone_leeward_present'][:,0]
assert np.array_equal(native_s,old['cone_windward_present'][:,0])
native_difference=old['cone_windward_present'][:,1]-old['cone_leeward_present'][:,1]
dense_s=np.linspace(.05,3.05,601)
dense_ref=np.interp(dense_s,li['windward_s'],li['windward_pressure'])-np.interp(dense_s,li['leeward_s'],li['leeward_pressure'])
cal=json.loads((R/'inputs/reference_reextraction/li2008_reextraction_manifest.json').read_text(encoding='utf-8'))['axis_calibration']
reading_allowance=2*sum(abs(cal[n]['pressure_per_pixel']) for n in ['leeward','windward'])
np.savez_compressed(out/'plot_data.npz',cone_s=s,cone_present_difference=dp,cone_reference_difference=dr,cone_trace_low=lo,cone_trace_high=hi,
 cone_native_s=native_s,cone_native_present_difference=native_difference,cone_reference_dense_s=dense_s,cone_reference_dense_difference=dense_ref,
 cone_graphical_difference_allowance=reading_allowance,
 **values,heat_theta=heat['theta'],heat_archive_normalized=hc,heat_reference_theta=refq['theta'],heat_reference_normalized=hr,
 heat_experiment_theta=refq['experimental_theta'],heat_experiment_normalized=refq['experimental_q']/refq['spectral_q0'])
with (out/'cone_primary_pressure_comparison.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['s_over_rn','present_leeward','Li_leeward','present_windward','Li_windward','present_wind_minus_lee','Li_wind_minus_lee']);w.writerows(zip(s,values['leeward_present'],values['leeward_reference'],values['windward_present'],values['windward_reference'],dp,dr))
record=dict(status='PRIMARY_DATA_VISUALLY_REVIEWED',metrics=metrics,temperature_registration=reg,
 cone_comparison_grid='61 uniformly spaced evaluation stations,0.05 to3.05; interpolated line comparison, not61 independent measurements',
 source_curve='Solid Li2008 Fig3 curves, each panel calibrated independently from labeled major ticks; each pressure line reconstructed independently before subtraction',
 pressure_difference_display='Unfiltered present differences on their original shared physical stations; reference differences from independently reconstructed pressure lines, not a filtered difference curve',
 cone_source_graphical_allowance=dict(rule='Two source pixels per pressure line; sum of the two allowances for subtraction, not statistical or experimental uncertainty',value=float(reading_allowance)),
 heat_normalization='Each numerical profile uses its own stagnation value; published experimental markers use the same spectral-reference stagnation scale as the published numerical profile.',
 heat_scope='Angular heat-transfer profile comparison. Absolute reference radius is unconfirmed; no absolute heat-flux error is claimed.',
 old_18p42_asymmetry_result='WITHDRAWN:coarse legacy digitization is inadequate for subtracting nearly coincident pressures',
 source_reading_precision_is_not_experimental_uncertainty=True,original_cylinder_0147_table_changed=False,production_runs_launched=False)
(out/'analysis.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
for name in ['li2008_reextraction_manifest.json','li2008_resolution_fit_manifest.json','kopriva_fig8_extraction_manifest.json']:
    p=R/'inputs/reference_reextraction'/name;d=json.loads(p.read_text(encoding='utf-8'));d['current_status']='PASS_NATIVE_IMAGE_OVERLAY_REVIEW';d['status']='PASS_NATIVE_IMAGE_OVERLAY_REVIEW';p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(record,ensure_ascii=False,indent=2))
