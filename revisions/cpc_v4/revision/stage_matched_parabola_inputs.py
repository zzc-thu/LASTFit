"""Matched compact verification inputs from dd59 only; never launches a solve."""
from pathlib import Path
import json,math,shutil,hashlib

root=Path(__file__).resolve().parents[1]
base=root/'code/LASTFit_dd59ee8e59a3_baseline'
dest=root/'inputs/paired_parabola_compact';dest.mkdir(parents=True,exist_ok=True)
Tf=2*math.pi/(15*(1+1/15));dt=Tf/65536
settings=dict(ModelType=1,AnalysisType=2,Geometry_Type=2,Nx=81,Nx_head=81,Ny=51,Nz=8,xim=.4,sigma_y=.75,yim=.2,Lz_start=0.,Lz_end=5.,R_head=.125,LModel=0.,theta_p_deg=0.,Pert_Type=1,k_infty=15.,epsilon=.0005,LNS_STEPS_MAX=32*65536,LNS_dt=dt,IF_Continue_LNS=0,AoA_Deg=0.,AoS_Deg=0.,Re_Ref=6026.6,Te_Ref=192.989,Mach_Ref=15.,Pr_Ref=.72,Gamma=1.4,TWall=5.1816,npx0=1,npz0=1,IF_Continue_Calculate=1,TotalTimeSteps=32*65536,StepsOutputScreen=1000,StepsWriteData=512,StepChangeCFLStart=1000,StepChangeCFL=1000,CFL_Start=.1,CFL_End=1.,IF_FixedDeltaTime=1,FixedDeltaTime=dt,Select_Kind_Solver=1,Select_Kind_Precon_Solver=0,Select_Scheme=5,Output_Residual_Mode=1)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
sources=sorted((base/'example/parabolic_lns/restart').glob('SF_Results*'))
copies=[]
for branch in ['NS','LNS']:
    folder=dest/branch;folder.mkdir(exist_ok=True)
    cfg=dict(settings);cfg['AnalysisType']=2 if branch=='NS' else 3;cfg['IF_Continue_Calculate']=1 if branch=='NS' else 0
    text='! V4 COMPARISON DESIGN, not a recovered manuscript production config.\n! Source baseline: dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13.\n! NOT validated for production. See ../contract.json and ../README.md.\n&InitialSettings\n'
    for k,v in cfg.items():text+=f'  {k} = '+(str(v) if isinstance(v,int) else format(v,'.17e').replace('e','d'))+',\n'
    text+='/\n';(folder/'Config.cfg').write_text(text,encoding='utf-8')
    targets=['RESU_STEADY','RESU'] if branch=='NS' else ['RESU_STEADY']
    for sub in targets:
        data=folder/sub;data.mkdir(exist_ok=True)
        for p in sources:
            to=data/p.name;shutil.copy2(p,to);assert sha(to)==sha(p)
            copies.append(dict(source=str(p.relative_to(root)),target=str(to.relative_to(root)),sha256=sha(to)))

contract=dict(source_commit='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',purpose='Matched compact-grid diagnostic inputs; not original manuscript production settings.',ready_for_production=False,solver_executed=False,grid=[81,51,8],same_baseflow_bytes=True,baseflow_source='Selected-commit parabolic_lns/restart: complete Ucons,x,y,z records. Original NL seed contains only Ucons.',baseflow_convergence_verified=False,L_ref_m=.1,Re_ref=6026.6,unit_Re_per_m=60266.,epsilon=.0005,k=15.,phase_speed=16/15,f0=1/Tf,period=Tf,time_step=dt,steps_per_period=65536,output_every_steps=512,samples_per_period=128,max_periods=32,legacy_time_step_changed=True,why_dt_changed='New diagnostic design aligns output to the prescribed forcing phase; it is not asserted to have been used for the paper, or to be stable/accurate before time refinement.',blocking_checks=['Unify the NS/primal/tangent outlet implementation and polar/metric branches from dd59.', 'Check the complete residual and shock-acceleration Taylor tests.', 'Verify baseflow convergence and grid/input compatibility.', 'Verify RK4/AB4 time integration, including H update and nonautonomous forcing treatment.', 'Check time-step convergence and measured local periodicity; do not blindly treat the last half as periodic.'],copies=copies)
(dest/'contract.json').write_text(json.dumps(contract,ensure_ascii=False,indent=2),encoding='utf-8')
(dest/'README.md').write_text('''# 两分支统一输入：抛物前缘紧凑网格诊断草案

**尚未运行，不是已复原的181×161×8论文生产配置，也不是验证通过的最终输入。**

所有数值设置和基流来源均限定在dd59ee8e59a3基准。两分支使用81×51×8网格、同一份完整四记录(Ucons,x,y,z)基流及相同激波文件；数据取自该提交的parabolic_lns/restart。原parabolic_nonlinear的flowsfg只有一个Ucons记录，不能直接满足当前四记录读入接口，因此没有继续传播这份不完整文件。

原两份Ucons在内部点的最大绝对差约5.47e-13，并非已证明有物理基流失配；文件哈希不同不能直接归因为3.90%误差。本目录用字节完全相同的输入消除这一来源歧义，但未证明原基流已收敛。

NS/Config.cfg与LNS/Config.cfg只在分析分支和初始化续算开关上不同，其他工况/网格/强迫/步长/输出间隔一致。L_ref=0.1m写在contract.json中，不向原程序不认识的namelist增加L_ref字段。

本次**新设计**dt=Tf/65536，输出每512步，因此每周期128点。NS的FixedDeltaTime与LNS的LNS_dt均为同一值。它用于之后的隔离验证，不能称为论文原步长，也不预设已经满足稳定性或时间精度。原文件均保存在../evidence。

contract.json的ready_for_production=false明确列出了出口/切线一致性、时间推进、基流收敛和采样验证等前置项。这里不提供自动启动生产计算的命令，避免在这些未核实条件下把诊断草案当作生产输入。
''',encoding='utf-8')
print(json.dumps({k:v for k,v in contract.items() if k not in ['copies','blocking_checks']},ensure_ascii=False))
