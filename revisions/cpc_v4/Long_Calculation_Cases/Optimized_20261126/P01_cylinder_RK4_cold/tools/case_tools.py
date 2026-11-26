"""Portable, standard-library-only preparation and validation for CPC v4 cases.
No command in this file starts a solver. Native runs are explicit PowerShell actions.
"""
from pathlib import Path
import argparse, csv, hashlib, json, math, re, shutil, sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def read(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def write(p,obj): Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def config(p):
    text='\n'.join(x.split('!',1)[0] for x in Path(p).read_text(encoding='utf-8-sig').splitlines())
    return {k.lower():float(v.replace('D','e').replace('d','e')) for k,v in
            re.findall(r'(?im)^\s*(\w+)\s*=\s*([-+0-9.eEdD]+)',text)}
def edit(text,key,val):
    out,n=re.subn(r'(?im)(^\s*'+re.escape(key)+r'\s*=\s*)[^,!\r\n]+',lambda m:m[1]+str(val),text)
    assert n==1,(key,n)
    return out
CONTRACT=['modeltype','geometry_type','nx','ny','nz','nx_head','npx0','npz0',
          'aoa_deg','aos_deg','re_ref','te_ref','pr_ref','twall','gamma','mach_ref',
          'xim','sigma_y','yim','lz_start','lz_end','r_head','lmodel','theta_p_deg','select_scheme']
DIRS=['INIT','RESU','RESU_STEADY','OUTPUT','TMP','LNSResults','checkfiles','CheckFiles']
def dirs(root):
    for name in DIRS: (root/name).mkdir(parents=True,exist_ok=True)
def verify(root):
    m=read(root/'case.json')
    for name,h in read(root/'files.sha256.json').items():
        assert sha(root/name)==h, 'File changed: '+name
    cfg=config(root/'Config.cfg')
    assert int(cfg['npx0']*cfg['npz0'])==m['ranks']
    assert [int(cfg[k]) for k in ['nx','ny','nz']]==m['grid']
    return m,cfg
def accepted(parent):
    a=read(parent/'accepted_baseflow.json')
    assert a['status']=='accepted' and a['production_flow_evidence_reviewed'] is True
    assert a['config_sha256']==sha(parent/'Config.cfg')
    assert a['exe_sha256']==sha(parent/'bin/SFSolver.exe')
    for name,h in a['checkpoint_sha256'].items(): assert sha(parent/name)==h,name
    return a
def prepare(root):
    m,c=verify(root)
    dirs(root)
    if not m['baseflow_case']:
        print('Fresh-start case: no checkpoint required.'); return
    parent=root.parent/m['baseflow_case']
    a=accepted(parent);pc=config(parent/'Config.cfg')
    assert all(c[k]==pc[k] for k in CONTRACT),'Baseflow grid/physics/partition mismatch'
    assert sha(parent/'bin/SFSolver.exe')==sha(root/'bin/SFSolver.exe'),'Different executable'
    targets=['RESU','RESU_STEADY']
    records={}
    for i in range(m['ranks']):
        for ext in ['flowsfg','shksfg']:
            name=f'SF_Results{i:05d}.{ext}'; src=parent/'RESU'/name
            assert f'RESU/{name}' in a['checkpoint_sha256']
            for target in targets:
                dst=root/target/name
                if dst.exists(): assert sha(dst)==sha(src),'Existing restart differs; use a new run directory'
                else: shutil.copy2(src,dst)
                records[f'{target}/{name}']=sha(dst)
    write(root/'prepared_baseflow.json',dict(parent=m['baseflow_case'],acceptance_sha256=sha(parent/'accepted_baseflow.json'),files=records))
    print('Accepted same-grid baseflow copied to RESU and RESU_STEADY.')
def preflight_input(root):
    m,c=verify(root)
    if m['baseflow_case']: prepare(root)
    out=root/'checks/preflight'
    assert not out.exists(),'Preflight already exists; keep its evidence and use a new case copy'
    out.mkdir(parents=True);dirs(out)
    t=(root/'Config.cfg').read_text(encoding='utf-8')
    for key,value in [('AnalysisType',1),('TotalTimeSteps',0),('LNS_STEPS_MAX',0)]:t=edit(t,key,value)
    if m['baseflow_case']:
        t=edit(t,'IF_Continue_Calculate',1)
        for f in (root/'RESU').glob('SF_Results*.*sfg'):shutil.copy2(f,out/'RESU'/f.name)
    (out/'Config.cfg').write_text(t,encoding='ascii')
    write(out/'probe_request.json',dict(case_config_sha256=sha(root/'Config.cfg'),probe_exe_sha256=sha(root/'bin/production_probe.exe')))
    print(out)
def metrics(path):
    with Path(path).open(encoding='utf-8-sig') as f:return {r['quantity']:float(r['value']) for r in csv.DictReader(f)}
def validate_probe(root):
    m,c=verify(root);out=root/'checks/preflight'
    req=read(out/'probe_request.json');vals=metrics(out/'probe_metrics.csv')
    assert req['case_config_sha256']==sha(root/'Config.cfg')
    assert req['probe_exe_sha256']==sha(root/'bin/production_probe.exe')
    assert all(math.isfinite(v) for v in vals.values())
    assert all(vals[k]>0 for k in ['min_J','min_rho','min_p','min_H','cfl_start_dt_bound'])
    if int(c['analysistype']) in [2,3]:
        assert c['fixeddeltatime']<=vals['cfl_start_dt_bound'], 'Candidate dt exceeds native initial CFL bound; refine ALL paired dt configs consistently'
        assert c['lns_dt']==c['fixeddeltatime']
    write(root/'preflight_pass.json',dict(status='PASS',config_sha256=sha(root/'Config.cfg'),metrics_sha256=sha(out/'probe_metrics.csv'),metrics=vals,
        boundary='Actual grid/state initialization and one RHS; neither nonlinear stability nor converged production solution.'))
    print('Preflight passed; production stability and convergence remain unproved.')
def run_check(root):
    m,c=verify(root)
    dirs(root)  # Empty native output directories may be absent after ZIP transfer.
    assert not m['hard_holds'], 'Unresolved prerequisites: '+'; '.join(m['hard_holds'])
    if m['baseflow_case']:
        p=read(root/'prepared_baseflow.json');a=accepted(root.parent/m['baseflow_case'])
        assert p['acceptance_sha256']==sha(root.parent/m['baseflow_case']/'accepted_baseflow.json')
        for name,h in p['files'].items(): assert sha(root/name)==h,'Restart changed after preparation'
    q=read(root/'preflight_pass.json')
    assert q['status']=='PASS' and q['config_sha256']==sha(root/'Config.cfg')
    if m['requires_pilot']:
        p=read(root/'pilot_acceptance.json')
        assert p['status']=='PASS' and p['config_sha256']==sha(root/'Config.cfg')
        assert p['stability_reviewed'] is True and p['resources_reviewed'] is True
        ev=root/p['evidence_file']; assert ev.is_file() and sha(ev)==p['evidence_sha256']
    assert not (root/'run_record.json').exists(),'Existing run: preserve it; make a separate copy for another run'
    print('Run inputs and gates verified. This command has not launched a solver.')
def freeze_baseflow(root,evidence):
    m,c=verify(root); assert int(c['analysistype'])==1
    ev=read(evidence)
    assert ev['production_flow_evidence_reviewed'] is True
    assert ev['grid_and_checkpoint_match_reviewed'] is True
    assert ev['iteration_error_budget_reviewed'] is True
    assert ev['saved_iteration']>0
    vals=metrics(root/ev['probe_metrics_file'])
    assert all(math.isfinite(v) for v in vals.values())
    assert min(vals[k] for k in ['min_J','min_rho','min_p','min_H'])>0
    tol=float(ev['scaled_rhs_tolerance']);assert tol>0
    assert max(vals[f'scaled_rhs_{i}'] for i in range(1,6))<=tol
    assert vals['shock_velocity_max']<=ev['shock_velocity_tolerance']
    assert vals['shock_acceleration_max']<=ev['shock_acceleration_tolerance']
    # Probe checkpoint identity must be recorded by the actual readback launcher.
    request=read(root/'checks/checkpoint_probe/probe_request.json')
    assert request['case_config_sha256']==sha(root/'Config.cfg')
    files={}
    for i in range(m['ranks']):
        for ext in ['flowsfg','shksfg']:
            name=f'RESU/SF_Results{i:05d}.{ext}'
            files[name]=sha(root/name)
            assert request['checkpoint_sha256'][name]==files[name]
    assert (root/ev['iteration_comparison_file']).is_file()
    assert not (root/'accepted_baseflow.json').exists(),'Existing acceptance cannot be overwritten'
    write(root/'accepted_baseflow.json',dict(status='accepted',production_flow_evidence_reviewed=True,
       config_sha256=sha(root/'Config.cfg'),exe_sha256=sha(root/'bin/SFSolver.exe'),checkpoint_sha256=files,
       evidence_sha256=sha(evidence),probe_metrics_sha256=sha(root/ev['probe_metrics_file']),saved_iteration=ev['saved_iteration']))
    print('Baseflow acceptance recorded; downstream prepare can now import these exact files.')
def checkpoint_input(root):
    m,c=verify(root);assert int(c['analysistype'])==1
    out=root/'checks/checkpoint_probe';assert not out.exists(),'Preserve earlier checkpoint readback'
    out.mkdir(parents=True);dirs(out)
    t=(root/'Config.cfg').read_text(encoding='utf-8')
    for key,value in [('IF_Continue_Calculate',1),('TotalTimeSteps',0),('AnalysisType',1)]:t=edit(t,key,value)
    (out/'Config.cfg').write_text(t,encoding='ascii');files={}
    for i in range(m['ranks']):
        for ext in ['flowsfg','shksfg']:
            name=f'SF_Results{i:05d}.{ext}';f=root/'RESU'/name
            files['RESU/'+name]=sha(f);shutil.copy2(f,out/'RESU'/name)
    write(out/'probe_request.json',dict(case_config_sha256=sha(root/'Config.cfg'),checkpoint_sha256=files))
    print(out)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=['verify','prepare','preflight-input','validate-probe','run-check','checkpoint-input','accept-baseflow'])
    ap.add_argument('--case',type=Path,default=ROOT);ap.add_argument('--evidence',type=Path)
    args=ap.parse_args();root=args.case.resolve()
    if args.action=='verify':verify(root);print('Static package integrity PASS')
    elif args.action=='prepare':prepare(root)
    elif args.action=='preflight-input':preflight_input(root)
    elif args.action=='validate-probe':validate_probe(root)
    elif args.action=='run-check':run_check(root)
    elif args.action=='checkpoint-input':checkpoint_input(root)
    else:
        assert args.evidence,'Supply a real reviewed evidence JSON; the example is not acceptance'
        freeze_baseflow(root,args.evidence)
