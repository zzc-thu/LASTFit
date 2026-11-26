"""Stage explicit new designs, preserving all historical inputs and frequencies."""
from pathlib import Path
import hashlib,json,re
R=Path(__file__).resolve().parents[1]
base=R/'code/LASTFit_dd59ee8e59a3_baseline'
out=R/'inputs/production_designs_v4'
assert not out.exists(), 'Refuse to overwrite staged designs'
out.mkdir()
def parse(s):
    s='\n'.join(line.split('!')[0] for line in s.splitlines())
    return {m[1].lower():float(m[2].strip().replace('D','e').replace('d','e'))
            for m in re.finditer(r'(\w+)\s*=\s*([-+\d.eEdD]+)',s)}
def update(s,values):
    for key,value in values.items():
        p=re.compile(r'(^\s*'+re.escape(key)+r'\s*=\s*)[^,!\n]+',re.M|re.I)
        s,n=p.subn(lambda m:m[1]+str(value),s)
        assert n==1,(key,n)
    return s
cases=[]
for kind,example,grids,flow in [
    ('C03_cylinder','circular_cylinder',[(51,31,20,51),(101,61,20,101),(201,121,20,201)],
      {'Te_Ref':format(39.6698,'.17g'),'TWall':format(210.02/39.6698,'.17g')}),
    ('C04_cone','blunt_cone_aoa1',[(60,76,20,25),(120,151,40,50),(240,301,80,100)],
      {'Te_Ref':'79.d0','TWall':format(294/79,'.17g')})]:
    source=base/'example'/example/'Config.cfg'; old=source.read_text(encoding='utf-8')
    p0=parse(old)
    for level,(nx,ny,nz,head) in enumerate(grids,1):
        name=f'{kind}/L{level}'; path=out/name;path.mkdir(parents=True)
        vals=dict(Nx=nx,Ny=ny,Nz=nz,Nx_head=head,npx0=2,npz0=2,IF_Continue_Calculate=0,
                  Select_Kind_Solver=3,Select_Kind_Precon_Solver=0,**flow)
        s=update(old,vals)
        s='! V4 NEW PRODUCTION DESIGN; not recovered original production settings.\n! Requires grid preflight and converged-flow/accuracy acceptance. No run started.\n'+s
        p=parse(s)
        for key in ['k_infty','epsilon','lns_dt','stepswritedata','fixeddeltatime','if_fixeddeltatime']:
            if key in p0:assert p0[key]==p[key],key
        (path/'Config.cfg').write_text(s,encoding='utf-8')
        cases.append(dict(id=name,grid=[nx,ny,nz],Nx_head=head,physical_points=nx*ny*nz,ranks=4,
                          config=str((path/'Config.cfg').relative_to(R)).replace('\\','/'),
                          source=str(source.relative_to(R)).replace('\\','/'),
                          sha256=hashlib.sha256((path/'Config.cfg').read_bytes()).hexdigest(),
                          ready_for_production=False,executed=False,
                          purpose='New同族细化设计，非历史生产配置',parameter_changes=vals,
                          pressure_target=1/(p['gamma']*p['mach_ref']**2),
                          dimensional_Twall=p['twall']*p['te_ref']))
manifest=dict(baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',cases=cases,
 frequency_sampling_postprocessing_changed=False,
 physical_parameters='Temperature precision now matches stated manuscript values; old files preserved.',
 status='Design staged; preflight/steady convergence/accuracy/performance still required')
(out/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(out/'README.md').write_text('''# 新设计的v4生产细化输入（未启动计算）

这里是从指定提交的示例建立的新设计，不是恢复出的旧论文生产配置。不得把这些输入或零步初始化检查写成已收敛流场。

- C03圆柱：51×31×20、101×61×20、201×121×20。圆柱的物理流动沿z均匀，因此仅细化表面和壁法向，固定展向20点；需独立确认展向均匀性。
- C04倾斜钝锥：60×76×20、120×151×40、240×301×80；极轴为半节点径向网格，Nx和Nz加倍、Ny−1加倍，Nx_head按比例25/50/100保持几何分段。
- 新温度输入使用论文所述物理值：圆柱T∞=39.6698 K、Tw=210.02 K，钝锥79 K和294 K；TWall由比值计算。旧示例的39.67、5.29、3.7215舍入值未覆盖。
- 保留所有频率／强迫／采样字段。设定新起算、GMRES=3、预条件=0、2×2分区；这是设计选择，不是生产稳定性或效率结论。
- 原时间步/CFL上限和总步数只是源输入的上限，不是已确定的收敛计划。正式启动前应以短先导运行确定可接受步长和停止条件，保存真实流场与激波RHS，不能只看接受增量。
- 原文钝锥30×101×40与示例120×151×40的历史含义仍需来源证据；本设计不猜测其全局／局部对应关系。
- 只允许在独立results运行目录暂存输入和输出，不向这些设计目录写求解结果。大网格未做本机内存及初始化验收。
''',encoding='utf-8')
print(json.dumps({'designs':len(cases),'frequencies_unchanged':True,'max_points':max(c['physical_points'] for c in cases)},ensure_ascii=False))
