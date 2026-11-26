from pathlib import Path
import sys,json,csv,math
R=Path(__file__).resolve().parents[1];D=R/'inputs/pointwise_sources';O=R/'results/pointwise_short';O.mkdir(exist_ok=True)
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
def load(path):
    lines=path.read_text(encoding='utf-8-sig').splitlines()
    first=next(l for l in lines if l.strip())
    try:[float(v) for v in first.replace(',',' ').split()];skip=0
    except ValueError:skip=1
    a=np.loadtxt(path,skiprows=skip,delimiter=',' if ',' in first else None)
    assert a.ndim==2 and a.shape[1]>=2 and np.all(np.isfinite(a))
    return a[:,:2]
def unique(a):
    order=np.argsort(a[:,0]);a=a[order];x,inv=np.unique(a[:,0],return_inverse=True)
    return np.column_stack([x,np.bincount(inv,weights=a[:,1])/np.bincount(inv)])
def compare(a,b,x_min=-np.inf):
    a=unique(a);b=b[(b[:,0]>=max(a[:,0].min(),x_min))&(b[:,0]<=a[:,0].max())]
    e=np.interp(b[:,0],a[:,0],a[:,1])-b[:,1]
    return dict(N=len(b),x_min=float(b[:,0].min()),x_max=float(b[:,0].max()),MAE=float(np.mean(abs(e))),
                RMS=float(np.sqrt(np.mean(e**2))),RRE_percent=float(100*np.sqrt(np.mean(e**2))/np.ptp(b[:,1])))
cases={};arrays={}
specs=[('p_wall','P_surface_present.dat','P_Surface_Zhong.dat',-1.),('p_shock','P_shock_present.dat','P_Shock_Zhong.dat',0.),
       ('w_wall','W_surface_pre.dat','W_surface_Zhong.dat',0.),('w_shock','W_shock_present.dat','W_Shock_Zhong.dat',0.)]
for key,p,f,shift in specs:
    a=load(D/'parabola'/p);a[:,0]+=shift;b=load(D/'parabola'/f)
    arrays[key+'_present']=unique(a);arrays[key+'_reference']=b
    cases[key]=compare(a,b,-.95)
    cases[key]['present_points']=len(a);cases[key]['reference_points']=len(b)
    cases[key]['header_handling']='Text header skipped only if first row is nonnumeric; no first numerical row dropped.'
# Explicit, reproducible physical-coordinate local polynomial differentiation.
derivative_meta={}
for surface in ['wall','shock']:
    a=arrays['p_'+surface+'_present'];x=a[:,0];y=a[:,1];der=np.zeros((len(x),3));der[:,0]=x
    for i in range(len(x)):
        lo=min(max(i-3,0),len(x)-7);sl=slice(lo,lo+7)
        scale=max(abs(x[sl]-x[i]));z=(x[sl]-x[i])/scale
        c=np.polynomial.polynomial.polyfit(z,y[sl],5)
        der[i,1]=c[1]/scale;der[i,2]=2*c[2]/scale**2
    assert np.all(np.isfinite(der));arrays['dp_'+surface]=der
    derivative_meta[surface]=dict(degree=5,points=7,coordinate='x shifted by Lref; pressure as in archived comparison files',
                                  note='New, explicitly specified postprocessing of archived pressure points, not a new CFD solution.')
cone={}
for key,p,f in [('leeward','Lee_P_S_Zhu.dat','Lee_P_S_Li.dat'),('windward','Wind_P_S_Zhu.dat','Wind_P_S_Li.dat')]:
    a=load(D/'cone'/p);b=load(D/'cone'/f)
    arrays['cone_'+key+'_present']=unique(a);arrays['cone_'+key+'_reference']=b
    cone[key]=compare(a,b);cone[key+'_s_ge_0p1']=compare(a,b,.1)
cylinder={}
for name in ['1.dat','span.dat','Zhong.dat']:
    a=load(D/'cylinder'/name);arrays['cyl_'+name]=a
    cylinder[name]=dict(points=len(a),x_range=[float(a[:,0].min()),float(a[:,0].max())],y_range=[float(a[:,1].min()),float(a[:,1].max())])
cylinder['span_vs_1']=compare(arrays['cyl_span.dat'],arrays['cyl_1.dat'])
cylinder['span_vs_Zhong']=compare(arrays['cyl_span.dat'],arrays['cyl_Zhong.dat'])
np.savez_compressed(O/'plot_curves.npz',**arrays)
analysis=dict(status='PASS',parabola=cases,cone=cone,cylinder=cylinder,derivative_postprocessing=derivative_meta,
  scope='Archived-data reanalysis only; repaired production flow convergence still pending',frequency_or_sampling_modified=False)
(O/'curve_analysis.json').write_text(json.dumps(analysis,ensure_ascii=False,indent=2),encoding='utf-8')
with (O/'parabola_errors.csv').open('w',encoding='utf-8',newline='') as f:
    fields=['case','N','x_min','x_max','MAE','RMS','RRE_percent'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
    for key,m in cases.items():w.writerow(dict(case=key,**{k:m[k] for k in fields[1:]}))
contract=dict(backend='Python; established existing Python source workflow',
 figures=[dict(name='parabola comparisons',core_conclusion='Present/reference curves and both pressure derivatives can be compared over the actually tabulated interval.',
   evidence='Four staged present/reference curve pairs; derivatives from scaled 7-point degree-5 local fits.',archetype='quantitative grid',
   risks=['Archived flow, not repaired solver output','State plotted pressure normalization explicitly','Consistent blue wall/red post-shock across all panels','Keep full comparison domain visible']),
 dict(name='HIFiRE normal profiles',core_conclusion='Long/short-meridian velocity and temperature profiles differ at three matched physical stations.',
   evidence='Six profiles read from original VTS fields; exact point values retained.',archetype='quantitative grid',
   risks=['No frequency or time-history reprocessing','Temperature ticks rounded without moving or interpolating profile values','All original profile points included'])],
 font='Times New Roman; italic physical symbols and upright units',exports=['PDF with embedded fonts','SVG editable text','PNG 300 dpi','TIFF 600 dpi'],
 manuscript_text_width_mm=160,source_data='inputs/pointwise_sources',integrity='No invented field values, no smoothing of measured profiles; derivative fitting explicitly declared.')
(R/'revision/pointwise_figure_contract.json').write_text(json.dumps(contract,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(analysis,ensure_ascii=True,indent=2))
