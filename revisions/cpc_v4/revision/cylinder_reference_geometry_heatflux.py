from pathlib import Path
import sys,json,hashlib,csv
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np,fitz
from PIL import Image,ImageDraw
out=R/'results/cylinder_reference_details';out.mkdir(exist_ok=True)
a=np.load(R/'results/available_restart_audit/circular_cylinder_midspan.npz')
xyz=np.stack([a[k] for k in ['X','Y','Z']],axis=-1)
h=np.linalg.norm(xyz-xyz[:,0:1,:],axis=-1);temp=a['T']
b=np.array([-25/12,4,-3,4/3,-1/4]);gradient=(temp[:,:5]@b)/(h[:,:5]@b)
grad_phys=np.empty(len(h))
for i in range(len(h)):
    scale=h[i,4];c=np.polynomial.polynomial.polyfit(h[i,:5]/scale,temp[i,:5],4);grad_phys[i]=c[1]/scale
Tinf=39.67;Tw=5.29*Tinf;radius=.0061468;gasR=287.05;gamma=1.4;Pr=.77
mu=1.4584e-6*Tw**1.5/(Tw+110.4);cp=gamma*gasR/(gamma-1);conductivity=mu*cp/Pr
Q=conductivity*Tinf/radius*gradient
theta=np.rad2deg(np.arctan2(a['Y'][:,0],1-a['X'][:,0]));keep=theta>=-1e-8
theta=theta[keep];Q=Q[keep];order=np.argsort(theta);theta=theta[order];Q=Q[order]
with (out/'archived_cylinder_wall_heatflux.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['theta_deg','heat_flux_into_wall_W_m2']);w.writerows(zip(theta,Q))
np.savez_compressed(out/'cylinder_geometry_heatflux.npz',theta=theta,heatflux=Q)
meta=dict(source='Locked dd59 circular_cylinder restart; immutable physical midspan nodes',wall_derivative='Fourth-order one-sided computational derivative divided by matching coordinate derivative; five physical wall-normal nodes',
          dimensional_assumptions=dict(Tinf_K=Tinf,Twall_K=Tw,radius_m=radius,gas_constant=gasR,gamma=gamma,Pr=Pr,mu_wall=mu,k_wall=conductivity),
          heatflux_stagnation_W_m2=float(Q[0]),heatflux_90deg_W_m2=float(Q[-1]),
          derivative_postprocessing_sensitivity_max_relative=float(np.max(abs(gradient-grad_phys))/np.max(abs(gradient))),
          kopriva_conditions_note='Figure8:Ma5.73,Re2050,Tinf71.4Rankine,Pr0.78,Tw/Tinf5.3. Pr and rounded wall temperature differ from archive; not exact input equality.',
          no_production_flow_solve=True)
(out/'analysis.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
