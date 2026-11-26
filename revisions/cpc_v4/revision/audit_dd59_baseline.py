"""Read-only audit of the author-selected Git commit and input provenance."""
from pathlib import Path
import subprocess, hashlib, json, csv, re, math, shutil

ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parent/'LASTFit'
COMMIT='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13'
BASE=ROOT/'code/LASTFit_dd59ee8e59a3_baseline'
OUT=ROOT/'revision/baseline_audit'; OUT.mkdir(parents=True,exist_ok=True)
INPUT=ROOT/'inputs'; INPUT.mkdir(exist_ok=True)
EVIDENCE=INPUT/'evidence'; EVIDENCE.mkdir(exist_ok=True)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return path.read_text(encoding='utf-8-sig',errors='replace')
def dump(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
tree=subprocess.check_output(['git','ls-tree','-r',COMMIT],cwd=REPO,text=True)
files=[]
for line in tree.splitlines():
    m=re.match(r'(\d+) blob ([a-f0-9]+)\t(.+)',line)
    if not m:continue
    rel=m[3]; p=BASE/rel; data=p.read_bytes()
    blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    assert blob==m[2],rel
    files.append(dict(path=rel,git_blob=blob,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)))
lock=dict(commit=COMMIT,origin='https://github.com/zzc-thu/LASTFit.git',baseline_path=str(BASE),verification='Every extracted file matches the selected commit Git blob, including original byte line endings.',file_count=len(files),all_blobs_match=True,solver_files_modified=False,files=files)
dump(ROOT/'code/baseline_lock.json',lock)

def config(path):
    txt='\n'.join(line.split('!')[0] for line in read(path).splitlines())
    result={}
    for m in re.finditer(r'\b([A-Za-z]\w*)\s*=\s*([^,\n/]+)',txt):
        value=m[2].strip().replace('D','e').replace('d','e')
        try:value=float(value)
        except ValueError:continue
        result[m[1].lower()]=value
    return result

def derived(c,L=None):
    ma=c.get('mach_ref'); gamma=c.get('gamma'); reynolds=c.get('re_ref')
    if ma is None or gamma is None:return {}
    aos=c.get('aos_deg',0);aoa=c.get('aoa_deg',0)
    ux=math.cos(math.radians(aoa))*math.cos(math.radians(aos))
    cphase=ux+(1/ma if c.get('pert_type')==1 else -1/ma if c.get('pert_type')==2 else 0)
    k=c.get('k_infty',0);omega=k*cphase;freq=omega/(2*math.pi)
    dt=c.get('lns_dt') if c.get('analysistype')==3 else c.get('fixeddeltatime') if c.get('if_fixeddeltatime')==1 else None
    dtout=dt*c.get('stepswritedata',0) if dt is not None else None
    return dict(p_inf=1/(gamma*ma**2),pressure_ratio_conversion=gamma*ma**2,phase_speed=cphase,omega=omega,f0_solver=freq,Tf_solver=1/freq if freq else None,actual_step_from_branch=dt,output_spacing_from_config=dtout,samples_per_period=1/(freq*dtout) if freq and dtout else None,Twall_K=c.get('twall',0)*c.get('te_ref',0) if c.get('twall',0)>0 else None,Re_ref=reynolds,L_ref_m=L,unit_Re_per_m=reynolds/L if reynolds is not None and L else None,aos_deg_explicitly_present='aos_deg' in c)

records=[]
paths=sorted((BASE/'example').rglob('*.cfg'))+sorted((BASE/'src/Config_Cases').glob('*.cfg'))+[BASE/'src/Config.cfg']
external=[Path(r'I:\Result\Un_Hifire_fine\E-4\Config.cfg'),Path(r'I:\E_backup_20260923\code\SF_3D\Elliptical cone\SF_3D\Config.cfg')]
for p in paths+external:
    if not p.exists():continue
    origin='selected_commit' if p.is_relative_to(BASE) else 'external_historical_evidence'
    rel=str(p.relative_to(BASE)).replace('\\','/') if origin=='selected_commit' else str(p)
    c=config(p)
    case=p.parent.name.lower()
    L=.1 if c.get('geometry_type')==2 and c.get('r_head')==.125 else 1. if c.get('mach_ref')==6 and c.get('r_head')==.00095 else None
    dest=EVIDENCE/(('baseline__'+str(p.relative_to(BASE)).replace('\\','__').replace('/','__')) if origin=='selected_commit' else 'external__'+('E4_Config.cfg' if p==external[0] else 'archived_parabola_Config.cfg'))
    shutil.copy2(p,dest)
    blockers=[]
    if origin=='external_historical_evidence':blockers.append('Historical config does not establish the executing source revision or exact manuscript run.')
    if 'hifire' in rel.lower() and c.get('modeltype')==2:blockers.append('Historical ModelType=2 is not HIFiRE in selected commit; migrate geometry and verify grid before use.')
    if 'config_e4_fine' in p.name.lower():blockers.append('Production record only; corresponding source revision differs and production restart is not in Git.')
    if 'aos_deg' not in c:blockers.append('AoS_Deg omitted; declare zero explicitly for future reproducibility, do not rely on implicit storage initialization.')
    if c.get('analysistype')==3:blockers.append('Selected-commit LNS operator does not contain production NS outlet/polar branches; not a validated NS tangent.')
    records.append(dict(origin=origin,path=rel,evidence_copy=str(dest.relative_to(ROOT)),sha256=sha(p),settings=c,derived=derived(c,L),blockers=blockers))
dump(INPUT/'configuration_inventory.json',records)
with (INPUT/'configuration_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
    names=['来源','配置','网格','MPI','ModelType','AnalysisType','Mach','Re_ref','L_ref_m','单位Re_每米','k','epsilon','f0_求解器','实际分支步长','输出间隔','每周期输出点','注意事项']
    w=csv.writer(f);w.writerow(names)
    for r in records:
        c,d=r['settings'],r['derived']
        w.writerow([r['origin'],r['path'],'x'.join(str(int(c.get(k,0))) for k in ['nx','ny','nz']),int(c.get('npx0',0)*c.get('npz0',0)),c.get('modeltype'),c.get('analysistype'),c.get('mach_ref'),c.get('re_ref'),d.get('L_ref_m'),d.get('unit_Re_per_m'),c.get('k_infty'),c.get('epsilon'),d.get('f0_solver'),d.get('actual_step_from_branch'),d.get('output_spacing_from_config'),d.get('samples_per_period'),' | '.join(r['blockers'])])

hist=[]
case_root=Path(r'I:\Result\Un_Hifire_fine')
for name in ['E-2','E-3','E-4']:
    folder=case_root/name
    masters=sorted((folder/'Pert').glob('Pert_Result_*.pvts')) if folder.exists() else []
    ids=[int(re.search(r'(\d+)\.pvts$',p.name)[1]) for p in masters]
    first=read(masters[0]) if masters else ''
    ext=re.search(r'WholeExtent="([^"]+)"',first)
    n=len(ids);delta=.0002
    hist.append(dict(case=name,config_exists=(folder/'Config.cfg').exists(),amplitude_from_config=config(folder/'Config.cfg').get('epsilon') if (folder/'Config.cfg').exists() else None,amplitude_folder_label_only=.05 if name=='E-2' else .005 if name=='E-3' else None,frame_count=n,frame_ids=ids,whole_extent=[int(x) for x in ext[1].split()] if ext else None,declared_assumed_save_interval=delta,legacy_relative_time_last=(n-1)*delta if n else None,absolute_time_origin_verified=False,late_indices_1based=[n//2+1,n] if n else None,late_relative_window=[(n//2)*delta,(n-1)*delta] if n else None))
dump(INPUT/'historical_hifire_series.json',hist)

evidence_paths=[
case_root/'analyze_e4_late_periodic.m',case_root/'compare_e_amplitude_effects.m',
case_root/'analysis_amplitude_comparison_E2_E3_E4/amplitude_comparison_summary.md',
case_root/'E-4/export_e4_harmonic_3d_paraview.m',
case_root/'E-4/paraview_harmonic_f0_3d/harmonic_f0_3d_summary.txt',
case_root/'E-4/analysis_unsteady_late_periodic/late_periodic_summary.txt',
case_root/'E-4/residuals-4.txt']
proof=[]
for i,p in enumerate(evidence_paths):
    if p.exists():
        dest=EVIDENCE/f'historical_{i:02}_{p.name}'
        shutil.copy2(p,dest)
        proof.append(dict(source=str(p),copy=str(dest.relative_to(ROOT)),sha256=sha(p)))
dump(OUT/'external_evidence_manifest.json',proof)

# Store representative precise source locations, using only the selected snapshot.
snippets={
 'NS_outlet':[('src/Calculate_Flux.f90',430,450),('src/Calculate_Flux.f90',531,570),('src/Calculate_Flux.f90',640,654)],
 'NS_pole':[('src/Calculate_Jaco.f90',763,789),('src/Calculate_Flux.f90',76,88),('src/Calculate_Flux.f90',128,138),('src/Module_FD_5th.f90',70,108)],
 'AD_primal':[('src/Complete_Flux_un.f90',243,267),('src/Complete_Flux_un.f90',492,510),('src/Complete_Flux_un.f90',1070,1115)],
 'active_tangent':[('src/Module_LNS.f90',300,329),('src/Complete_Flux_un_d.f90',2703,2718),('src/Module_LNS.f90',614,628)],
 'normalization':[('src/Read_Para.f90',157,184),('src/Module_RK4.f90',171,196),('src/Module_LNS.f90',926,941)],
 'unsteady_metric_path':[('src/main.f90',203,224),('src/Module_RK4.f90',245,255),('src/Module_RK4.f90',321,331),('src/Module_RK4.f90',396,406)],
}
for name,entries in snippets.items():
    lines=[]
    for rel,a,b in entries:
        data=read(BASE/rel).splitlines();lines.append(f'## {rel}:{a}-{b}\n')
        lines.extend(f'{i}: {data[i-1]}' for i in range(a,min(b,len(data))+1))
    (OUT/(name+'.txt')).write_text('\n'.join(lines)+'\n',encoding='utf-8')

pair=[]
for case in ['parabolic_nonlinear','parabolic_lns']:
    d=BASE/'example'/case/'restart'
    pair.append(dict(case=case,files={p.name:sha(p) for p in sorted(d.glob('SF_Results*'))}))
dump(INPUT/'compact_parabola_baseflow_hashes.json',dict(records=pair,baseflow_identical=pair[0]['files']==pair[1]['files']))

constants=dict(convention='x=x*/L_ref; t=t* U_inf*/L_ref; rho=rho*/rho_inf*; u=u*/U_inf*; T=T*/T_inf*; p=p*/(rho_inf* U_inf*^2)',pressure_plot_ratio='p/p_inf = gamma M_inf^2 p_solver',acoustic_peak='|u_prime|=epsilon; |rho_prime|=epsilon M; |p_prime|=epsilon/M',sutherland_K=110.4,config_Twall='Twall=Twall*/Te_Ref, not Kelvin',Re_ref='rho_inf* U_inf* L_ref / mu_inf*',unit_Re='Re_ref/L_ref [1/m]',coordinate_metadata='L_ref is absent from baseline namelist; physical embedding belongs in explicit sidecar metadata, not an unsupported namelist key.',cases=[dict(case='circular cylinder',L_ref='physical cylinder radius R, dimensional R unspecified',Re_ref=2050),dict(case='parabolic leading edge',L_ref_m=.1,Re_ref=6026.6,unit_Re_per_m=60266,nondimensional_radius=.125,dimensional_radius_m=.0125),dict(case='blunt cone',L_ref='physical nose radius r_n, dimensional radius unspecified',Re_ref=10000),dict(case='HIFiRE',L_ref_m=1.,basis='R_head=0.00095 is interpreted as dimensional nose radius 0.95 mm / L_ref; this is the explicit consistent embedding, not a namelist parameter.',Re_ref=10.2e6,unit_Re_per_m=10.2e6,k=3700,M=6,c_phase=7/6,omega=3700*7/6,f0=3700*7/6/(2*math.pi),Tf=2*math.pi/(3700*7/6),old_666p67_is_forcing=False)])
dump(INPUT/'normalization_contract.json',constants)
print(json.dumps(dict(selected_commit=COMMIT,verified_files=len(files),configuration_records=len(records),historical_series=[{k:v for k,v in x.items() if k not in ['frame_ids']} for x in hist],compact_baseflow_identical=pair[0]['files']==pair[1]['files'],hifire_true_frequency=constants['cases'][-1]['f0']),ensure_ascii=False))
