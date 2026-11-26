"""Validate staged namelists, common record files and physical-scale identities."""
from pathlib import Path
import re,json,struct,math,hashlib
root=Path(__file__).resolve().parents[1]
base=root/'code/LASTFit_dd59ee8e59a3_baseline'
def cfg(p):
    text='\n'.join(s.split('!')[0] for s in p.read_text(encoding='utf-8').splitlines());out={}
    for m in re.finditer(r'\b(\w+)\s*=\s*([^,\n/]+)',text):
        out[m[1].lower()]=float(m[2].strip().replace('D','e').replace('d','e'))
    return out
source=(base/'src/Read_Para.f90').read_text(encoding='utf-8')
namelist=re.search(r'namelist\s*/InitialSettings/(.*?)(?:\n\s*\n)',source,re.I|re.S)[1]
allowed=set(x.lower() for x in re.findall(r'\b[A-Za-z]\w*\b',namelist))
allfiles=list((root/'inputs/paired_parabola_compact').glob('*/Config.cfg'))+list((root/'inputs/hifire_same_setup').glob('*/*/Config.cfg'))
for p in allfiles:assert set(cfg(p))<=allowed,(str(p),set(cfg(p))-allowed)
pair=root/'inputs/paired_parabola_compact'
a,b=cfg(pair/'NS/Config.cfg'),cfg(pair/'LNS/Config.cfg')
diff={k:[a[k],b[k]] for k in a if a[k]!=b[k]}
assert set(diff)=={'analysistype','if_continue_calculate'},diff
assert a['fixeddeltatime']==a['lns_dt']==b['fixeddeltatime']==b['lns_dt']
period=2*math.pi/(a['k_infty']*(1+1/a['mach_ref']))
assert abs(period/a['fixeddeltatime']-65536)<1e-8
assert abs(period/(a['fixeddeltatime']*a['stepswritedata'])-128)<1e-10
common=[]
for folder in [pair/'NS/RESU',pair/'NS/RESU_STEADY',pair/'LNS/RESU_STEADY']:
    entries={}
    for p in sorted(folder.glob('SF_Results*')):
        entries[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
        sizes=[]
        with p.open('rb') as f:
            while True:
                head=f.read(4)
                if not head:break
                n=struct.unpack('<i',head)[0];f.seek(n,1);tail=struct.unpack('<i',f.read(4))[0]
                assert n==tail;sizes.append(n)
        assert sizes==([2484720,496944,496944,496944] if p.suffix=='.flowsfg' else [9744,9744]),(p,sizes)
    assert len(entries)==2;common.append(entries)
assert common[0]==common[1]==common[2]
families=[]
for family in ['legacy_record','dd59_migration_draft']:
    rows=[cfg(root/f'inputs/hifire_same_setup/{family}/{case}/Config.cfg') for case in ['E-4','E-3','E-2']]
    assert [r['epsilon'] for r in rows]==[.0005,.005,.05]
    assert all({k:v for k,v in r.items() if k!='epsilon'}=={k:v for k,v in rows[0].items() if k!='epsilon'} for r in rows)
    assert all(r['modeltype']==(2 if family=='legacy_record' else 4) for r in rows)
    families.append(family)
result=dict(status='PASS',scope='Namelist keys, parameter equality, staged native record lengths/checksums and scale identities only; no solver/MPI/Taylor/CFD run.',namelists_checked=len(allfiles),common_baseflow_byte_identical=True,flow_record_count=4,shock_record_count=2,only_parabola_branch_differences=diff,hifire_families_epsilon_only=families,hifire_f0=3700*(1+1/6)/(2*math.pi),all_cases_ready_for_production=False)
(root/'inputs/unified_input_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False))
