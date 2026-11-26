"""Read immutable dd59 restarts without advancing the solver; expose actual grid/field provenance."""
from pathlib import Path
import sys,struct,json,hashlib,math,re
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,r'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
import numpy as np
def recs(p):
    data=p.read_bytes();off=0;out=[]
    while off<len(data):
        n=struct.unpack_from('<i',data,off)[0];assert n>0 and off+n+8<=len(data)
        assert struct.unpack_from('<i',data,off+4+n)[0]==n
        out.append(np.frombuffer(data,dtype='<f8',count=n//8,offset=off+4));off+=n+8
    return out
def cfg(p):
    s='\n'.join(x.split('!')[0] for x in p.read_text(encoding='utf-8').splitlines())
    return {k.lower():float(v.replace('D','e').replace('d','e')) for k,v in re.findall(r'(?im)^\s*(\w+)\s*=\s*([-+.0-9eEdD]+)',s)}
out=R/'results/available_restart_audit';out.mkdir(exist_ok=True);report=[]
base=R/'code/LASTFit_dd59ee8e59a3_baseline/example'
for label in ['circular_cylinder','blunt_cone_aoa1','parabolic_lns','parabolic_nonlinear']:
    d=base/label;c=cfg(d/'Config.cfg');nx,ny,nz,px,pz=[int(c[k]) for k in ['nx','ny','nz','npx0','npz0']]
    files=sorted((d/'restart').glob('*.flowsfg'));kglobal=max(0,nz//2-1)
    values={n:np.full((nx,ny),np.nan) for n in ['X','Y','Z','P','T','Rho','U','V','W']};H=np.zeros(nx);V=H.copy();records=[]
    matches=True
    for rank in range(px*pz):
        ix=rank%px;kz=rank//px
        ni=nx//px+(ix<nx%px);nk=nz//pz+(kz<nz%pz)
        i0=(nx//px)*ix+min(ix,nx%px);k0=(nz//pz)*kz+min(kz,nz%pz)
        f=d/'restart'/f'SF_Results{rank:05d}.flowsfg';a=recs(f)
        points=(ni+6)*ny*(nk+6);expected=5*points
        records.append(dict(file=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),record_sizes=[len(x)*8 for x in a],expected_first_bytes=expected*8))
        if len(a[0])!=expected:matches=False;continue
        if not(k0<=kglobal<k0+nk):continue
        local_k=kglobal-k0+3;ii=slice(3,3+ni);gi=slice(i0,i0+ni)
        q=a[0].reshape((5,ni+6,ny,nk+6),order='F')[:,ii,:,local_k]
        rho=q[0];u,v,w=q[1:4]/rho
        p=(c['gamma']-1)*(q[4]-.5*rho*(u*u+v*v+w*w));t=c['gamma']*c['mach_ref']**2*p/rho
        for name,a0 in [('P',p),('T',t),('Rho',rho),('U',u),('V',v),('W',w)]:values[name][gi,:]=a0
        if len(a)==4:
            for name,array in zip(['X','Y','Z'],a[1:]):values[name][gi,:]=array.reshape((ni+6,ny,nk+6),order='F')[ii,:,local_k]
        shock=recs(f.with_suffix('.shksfg'));H[gi]=shock[0].reshape((ni+6,nk+6),order='F')[ii,local_k];V[gi]=shock[1].reshape((ni+6,nk+6),order='F')[ii,local_k]
    item=dict(case=label,grid=[nx,ny,nz],partition=[px,pz],native_files=len(files),record_shape_matches_Config=matches,records=records)
    if matches and np.all(np.isfinite(values['T'])):
        item.update(raw_wall_temperature_ratio=[float(values['T'][:,0].min()),float(values['T'][:,0].max())],
          expected_config_wall_ratio=c['twall'],max_shock_velocity=float(np.max(abs(V))),temperature_range=[float(values['T'].min()),float(values['T'].max())])
        np.savez_compressed(out/(label+'_midspan.npz'),**values,H=H,Vshock=V)
        if label=='circular_cylinder' and np.all(np.isfinite(values['X'])):
            # The released cylinder is centred at x/R=1; its nose is x/R=0.
            theta=np.degrees(np.arctan2(values['Y'][:,0],1-values['X'][:,0]));cp=2*(values['P'][:,0]-1/(c['gamma']*c['mach_ref']**2))
            curve=np.genfromtxt(Path(r'F:/其他/vadition case/round/span.dat'),skip_header=1)
            pos=theta>=-1e-10;order=np.argsort(theta[pos]);t0=theta[pos][order];cp0=cp[pos][order]
            interpolated=np.interp(curve[:,0],t0,cp0)
            item.update(wall_coordinate_ranges={n:[float(values[n][:,0].min()),float(values[n][:,0].max())] for n in ['X','Y','Z']},
              original_curve_match=dict(raw_curve_points=len(curve),native_positive_side_points=len(t0),max_abs_Cp_difference=float(np.max(abs(interpolated-curve[:,1])))),
              stagnation_shock_height=float(H[np.argmin(values['X'][:,0])]))
    report.append(item)
(out/'restart_inventory_and_shape_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps([{k:v for k,v in x.items() if k!='records'} for x in report],ensure_ascii=False,indent=2))
