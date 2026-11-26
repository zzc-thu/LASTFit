"""Expanded metadata-only search for historical cone fields and archives."""
from pathlib import Path
import os,re,json,time
R=Path(__file__).resolve().parents[1]
O=R/'results/five_degree_deep_search';O.mkdir(exist_ok=True)
roots=[Path(x) for x in ['F:/phd/ShockFitting','F:/phd/转捩模式','F:/phd/高超声速湍流转捩解算器集成研发',
 'F:/计算程序','F:/其他/vadition case','F:/其他/code','F:/其他/RunParallel','F:/git/shockfittingparallel',
 'F:/article/博士','F:/article/硕士','F:/article/鍗氬＋','F:/master/master','F:/BaiduNetdiskDownload','F:/下载',
 'E:/code','E:/CodexArchive','E:/codex','I:/Code','I:/E_backup_20260923/code','I:/E_backup_20260923/其他',
 'I:/E_backup_20260923/博论','I:/1024','I:/1029','I:/1030','I:/1120',
 'C:/Users/zzc/Downloads','C:/Users/zzc/Desktop','C:/Users/zzc/Documents','D:/zzc/Documents'] if Path(x).exists()]
wechat=Path('F:/wechat/xwechat_files')
if wechat.exists():
 for p in wechat.glob('wxid*'):
  for suffix in ['msg/file','FileStorage/File']:
   if (p/suffix).exists():roots.append(p/suffix)
skip={'.git','.svn','.vs','.idea','__pycache__','python_packages','site-packages','node_modules','.venv','venv',
 'npm-cache','npm-global','cpc_v4','texlive','matlab','packages','cache','factor_cache','work_runs',
 'CMakeFiles','obj','bin','x64','x86','debug','release','screenshots','images','photos','照片'}
skip={x.lower() for x in skip}
counts=[];groups=[];configs=[];archives=[];data=[];errors=[]
hint=re.compile(r'lastfit|shock.?fit|sinm6|m6a1|aoa.?1|blunt.?cone|cone|SF[_\s-]?3D',re.I)
archive_ext=('.zip','.rar','.7z','.tar','.tar.gz','.tgz','.tar.xz')
seen=set()
def save():
 out=dict(roots=[str(x) for x in roots],completed_roots=counts,configurations=configs,field_groups=groups,
  archives=archives,selected_profile_files=data,errors=errors,solver_executed=False)
 (O/'expanded_inventory.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
def parse(p):
 text=p.read_text(encoding='utf8',errors='replace')
 clean='\n'.join(x.split('!')[0] for x in text.splitlines())
 vals={k.lower():float(v.replace('D','E').replace('d','e')) for k,v in re.findall(r'^\s*(\w+)\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[dDeE][+-]?\d+)?)',clean,re.M)}
 return {k:v for k,v in vals.items() if k in ['modeltype','analysistype','mach_ref','mach','theta_p_deg','aoa_deg','nx','ny','nz','r_head','gamma','te_ref','twall','re_ref']}

for root in roots:
 nd=nf=0;started=time.monotonic()
 for folder,dirs,files in os.walk(root,followlinks=False,onerror=lambda e:errors.append(str(e))):
  dirs[:]=[x for x in dirs if x.lower() not in skip and not Path(folder,x).is_symlink() and not Path(folder,x).is_junction()]
  key=os.path.normcase(os.path.abspath(folder))
  if key in seen:dirs[:]=[];continue
  seen.add(key);nd+=1;nf+=len(files)
  field_names=[x for x in files if x.lower().endswith(('.pvts','.vts','.vtk','.flowsfg','.shksfg','.plt','.cgns'))]
  if field_names:
   pvts=[x for x in field_names if x.lower().endswith('.pvts')]
   native=[x for x in field_names if x.lower().endswith('.flowsfg')]
   independent=[x for x in field_names if x.lower().endswith(('.plt','.cgns','.vtk'))]
   # Keep all PVTS metadata names: early and late snapshots can belong to
   # different configurations, so latest-only search is insufficient.
   groups.append(dict(directory=folder,field_count=len(field_names),pvts=pvts,native_flow=native,
    native_shock_count=sum(x.lower().endswith('.shksfg') for x in field_names),standalone=independent[:100],
    vts_samples=[x for x in field_names if x.lower().endswith('.vts')][:4],hint=bool(hint.search(folder))))
  for name in files:
   low=name.lower();p=Path(folder,name)
   if (low.endswith(('.cfg','.nml','.input')) and (low.startswith(('config','input')) or 'namelist' in low)):
    try:
     if p.stat().st_size<300000:
      v=parse(p)
      if v and (hint.search(folder) or v.get('modeltype')==2 or abs(v.get('theta_p_deg',0)-5)<1e-4):configs.append(dict(path=str(p),parameters=v))
    except (OSError,ValueError) as e:errors.append(str(e))
   if low.endswith(archive_ext):
    try:
     size=p.stat().st_size
     strong=bool(hint.search(name));context=bool(hint.search(folder))
     sf_context=any(x.lower() in ['sf','sf_3d','shockfitting','cpc'] for x in p.parts)
     if strong or context or sf_context:archives.append(dict(path=str(p),bytes=size,priority=3 if strong else 2 if context else 1))
    except OSError as e:errors.append(str(e))
   if low.endswith(('.dat','.csv','.mat','.npz')) and (re.search(r'(lee|wind|m6a1|cone|press|resid)',name,re.I) and hint.search(folder)):
    data.append(str(p))
  if nd%250==0:
   save();print('Progress',root,nd,'directories',nf,'files; field groups',len(groups),flush=True)
 counts.append(dict(root=str(root),directories=nd,files=nf,seconds=round(time.monotonic()-started,2)))
 save();print('Completed',root,nd,'directories',nf,'files; groups',len(groups),'archives',len(archives),flush=True)
print('EXPANDED_INVENTORY_COMPLETE',len(groups),'field directories',len(archives),'archives',flush=True)
