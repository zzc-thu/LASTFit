from pathlib import Path
import json,re,hashlib
root=Path(__file__).resolve().parents[1]
base=root/'code/LASTFit_dd59ee8e59a3_baseline/example/hifire5_acoustic/Config_E4_fine.cfg'
dest=root/'inputs/hifire_same_setup';dest.mkdir(parents=True,exist_ok=True)
original=base.read_text(encoding='utf-8-sig')
records=[]
for name,epsilon in [('E-4',5e-4),('E-3',5e-3),('E-2',5e-2)]:
    text,n=re.subn(r'(?im)^(\s*epsilon\s*=\s*)[^!\r\n,]+',lambda m:m[1]+format(epsilon,'.12g')+'        ',original,count=1)
    assert n==1
    folder=dest/'legacy_record'/name;folder.mkdir(parents=True,exist_ok=True)
    p=folder/'Config.cfg';p.write_text(text,encoding='utf-8')
    records.append(dict(case=name,epsilon=epsilon,path=str(p.relative_to(root)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),historical_original_file_found=name=='E-4',parameter_source='Author explicitly confirmed E2/E3 differ from E4 only in epsilon; epsilon values match manuscript.',code_compatible_as_is=False,reason='Legacy ModelType=2 is a different geometry in dd59; this file preserves historical settings, not a runnable migration.'))
    migration=re.sub(r'(?im)^(\s*ModelType\s*=\s*)2\b',r'\g<1>4',text,count=1)
    if not re.search(r'(?im)^\s*AoS_Deg\s*=',migration):migration=migration.replace('&InitialSettings','&InitialSettings\n  AoS_Deg = 0.d0, ! Explicit zero sweep for dd59 migration draft',1)
    folder=dest/'dd59_migration_draft'/name;folder.mkdir(parents=True,exist_ok=True)
    (folder/'Config.cfg').write_text('! NOT VALIDATED: dd59 geometry migration draft; see ../../contract.json\n'+migration,encoding='utf-8')
    if name=='E-4':
        lns=re.sub(r'(?im)^(\s*AnalysisType\s*=\s*)2\b',r'\g<1>3',migration,count=1)
        lns=re.sub(r'(?im)^(\s*IF_Continue_Calculate\s*=\s*)1\b',r'\g<1>0',lns,count=1)
        lns=re.sub(r'(?im)^(\s*IF_Continue_LNS\s*=\s*)[01]\b',r'\g<1>0',lns,count=1)
        folder=dest/'dd59_migration_draft/E-4_LNS';folder.mkdir(parents=True,exist_ok=True)
        (folder/'Config.cfg').write_text('! NOT VALIDATED: matched E4 LNS migration draft; missing validated production baseflow\n'+lns,encoding='utf-8')
contract=dict(code_baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',author_confirmation='2026-11-25: HIFiRE E-2 and E-3 use E-4 settings with epsilon changed only.',local_and_git_search='164 local CFGs plus all 13 historical Git CFG paths searched; no separate original E2/E3 CFG found in those scopes.',historical_config_source=str(base.relative_to(root)),settings_equal_except_epsilon=True,L_ref_m=1.,rho_scale='rho_inf*',velocity_scale='U_inf*',pressure_scale='rho_inf* U_inf*^2',temperature_scale='T_inf*',time_scale='L_ref/U_inf*',Re_ref=10.2e6,Mach=6.,Te_ref_K=52.,k=3700.,f0_solver=687.0188376800149,legacy_postprocessing_frequency=666.6666666667,NS_dt=1e-7,LNS_dt=1e-7,output_steps=2000,output_dt=.0002,samples_per_period=7.277820819126934,ready_for_production=False,solver_launched=False,records=records,blocking_items=['Compare generated dd59 ModelType=4 geometry, metrics and wall-normal rays against the archived production grid.', 'Unify NS/primal/tangent outlet and pole branches; run Taylor and GCL tests.', 'Locate or regenerate a validated 192-rank common steady baseflow for the 160x151x160 grid.', 'Resolve absolute physical timestamps and total simulation duration; do not infer from a reset analysis time axis.', 'Increase and verify harmonic sampling for new runs; use prescribed f0 rather than a peak bin.'])
(dest/'contract.json').write_text(json.dumps(contract,ensure_ascii=False,indent=2),encoding='utf-8')
(dest/'README.md').write_text('''# HIFiRE三幅值统一工况

作者已确认E-2、E-3只在E-4基础上改变epsilon。数值分别为0.05、0.005、0.0005。已检查164份本机CFG和Git全部13条历史CFG路径，在这些范围内未找到独立的E-2/E-3原配置；因此文件标为“作者确认后重建”，而非冒充找到历史原件。

`legacy_record/`三份配置仅epsilon不同，全部源于指定dd59提交的Config_E4_fine.cfg；历史ModelType=2保持原样。该编号在dd59代表slender body，不是HIFiRE，因此这些历史记录不能直接拿来运行。

`dd59_migration_draft/`将ModelType映射为4，并显式补AoS_Deg=0。其他工况、网格、强迫、步长和输出步距相同；另有匹配E-4的LNS分支草案。修改编号不是几何迁移验证，所有这些草案仍是ready_for_production=false，尚未运行。生产网格、指标、共用基流、出口/极轴及切线验证完成前，不能称为可直接复现论文的配置。

量纲统一为L_ref=1m、Re_ref=10.2e6、p以rho_inf U_inf²归一化。k=3700与M=6对应求解器频率687.01883768；旧后处理666.66666667来自有限窗频谱/硬编码，不是时间单位转换。保持旧输出设置时，每周期约7.28点；新谐波计算需提高并验证采样，不把此旧设置当作推荐精度。

全部来源、哈希及未通过的前置项见contract.json。v3、Git原仓库和I盘原始数据均未修改。
''',encoding='utf-8')
print(json.dumps(dict(configurations=7,ready_for_production=False,author_confirmed_epsilon_only=True),ensure_ascii=False))
