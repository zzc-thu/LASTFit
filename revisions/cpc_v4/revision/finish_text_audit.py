from pathlib import Path
import json,re,math,hashlib,csv
R=Path(__file__).resolve().parents[1];D=R/'revision'
T=192.989;gasR=287.05;gamma=1.4;Mach=15.;Re=6026.6;L=.1
mu=1.4584e-6*T**1.5/(T+110.4);vel=Mach*math.sqrt(gamma*gasR*T);rho=Re*mu/(vel*L);pressure=rho*gasR*T
assert abs(rho*vel*L/mu-Re)<1e-10
(D/'parabola_dimensional_reconstruction.json').write_text(json.dumps(dict(
 temperature_K=T,chosen_air_gas_constant_J_kg_K=gasR,reference_Re=Re,reference_length_m=L,
 viscosity_Pa_s=mu,velocity_m_s=vel,density_kg_m3=rho,pressure_Pa=pressure,
 scope='Reconstructed dimensional embedding from stated nondimensional parameters and explicit ideal-air R; not recovered historical production input',
 baseline_config='code/LASTFit_dd59ee8e59a3_baseline/example/parabolic_nonlinear/Config.cfg',
 frequency_or_inputs_modified=False),indent=2),encoding='utf-8')
p=D/'update_implicit_manuscript.py';s=p.read_text(encoding='utf-8')
anchor="frozen=[p for p in before.split"
assert anchor in s
insert=r'''change('Zhong and Dong applied high-order shock-fitting to three-dimensional hypersonic flow over an elliptic cone',
       'Zhong and Dong used a three-dimensional fifth-order shock-fitting scheme for hypersonic flow over a blunt 2:1 elliptic cone','Explicitly attribute the earlier three-dimensional fifth-order scheme')
change('Chen and Fu investigated implicit convergence acceleration, including line relaxation, for high-order shock-fitting',
       'Chen and Fu developed implicit convergence acceleration, including line relaxation, for high-order shock-fitting','Attribute the inherited implicit line-relaxation method')
needle='The steady base-flow solution is compared with the reference data of'
reconstruction=(r'For a dimensional ideal-air interpretation with $R^*=287.05~{m J,kg^{-1},K^{-1}}$, these parameters give '
 r'$U_infty^*=M_inftysqrt{gamma R^*T_infty^*}=4177.345~{m m,s^{-1}}$ and, using the viscosity law in Section~3.1, '
 r'$mu_infty^*=1.288771	imes10^{-5}~{m Pa,s}$. The density and pressure reconstructed from the stated Reynolds number are '
 r'$ho_infty^*=Reymu_infty^*/(U_infty^*L_{m ref})=1.859292	imes10^{-4}~{m kg,m^{-3}}$ and '
 r'$p_infty^*=ho_infty^*R^*T_infty^*=10.3000~{m Pa}$. These values specify a consistent dimensional embedding of the reported nondimensional case; they are not recovered historical production-input records.'+'\n\n')
change(needle,reconstruction+needle,'Provide a reproducible dimensional parabolic freestream without claiming recovered production data')
'''
s=s.replace(anchor,insert+'\n'+anchor,1);p.write_text(s,encoding='utf-8')
states={
'R1.1b':'共享算子及再生成已核验；完整13配置／780项Taylor与13组隐式短验收通过；时间修复后另有2配置／120项抽检。生产基流和NS/LNS响应仍待长算。',
'R1.1c':'已修复RK4起步、AB4强迫历史及H′同步推进；4组时间短测与解析振子四阶趋势通过。实际NS/LNS步长独立性仍待L05；181×161×8历史配置未找到。',
'R1.3':'正文已说明有限窗口／采样分辨率的局限；按作者要求冻结频率、旧采样和后处理，未重提谱或改图。匹配窗口的新生产证据另列，不冒称已完成。',
'R1.4b':'输入对应687.01883768，旧采样分析为666.67；正文保留帧数／间隔及有限窗口解释。按作者要求暂不修改频率、采样、后处理及旧图。',
'R1.7':'已补差分系数、闭合与黏性构造、特征矩阵；一阶／五阶及相关边界原生检查通过。实际流场全局空间收敛仍待L02/L03。',
'R1.M01':'已明确Zhong与Dong的三维五阶钝2:1椭圆锥方案，并将隐式线松弛方法归属Chen与Fu；现有引用保留。',
'R1.M02':'正文和附录采用M∞，参考Mach与实际局部／相对Mach已区分；未发现正文仍使用Ma或未定义的独立M。',
'R1.M03':'已补μ0单位，并按指定代码Csutherland=110.4 K统一正文；未改物理输入。',
'R1.M04':'网格分布改用g(η)，总焓改用H_tot；H为激波高度，图12的h仅为壁面距离，正文／图注已说明。',
'R1.M05':'已按实际监控代码给出MPI局部平均绝对更新范数、采样点及无体积／初值归一化；明确其不是真实RHS范数或性能证据。',
'R1.M06':'已明确6026.6为Lref=0.1 m上的Re，并补选择R*=287.05时重建的ρ∞*=1.859292e-4 kg/m³、p∞*=10.3000 Pa；明确非找回的历史生产记录，原181×161×8配置仍缺。',
'R1.M07':'需原始比较曲线／绘图数据后显示完整区间，不能从旧位图推造曲线；列入非长算资料缺项。',
'R1.M08':'待取得并核对原曲线／绘图源后统一颜色及数据归属；23张旧图本轮未改。',
'R1.M09':'缺原始场与色域资料，不能猜造数值色条；列入非长算资料缺项。',
'R1.M10':'需原温度剖面数据／绘图源才能准确重绘刻度；旧图本轮未改。',
'R1.M11':'图注已改为包含启动阶段的扰动历史，不再称该面板为晚时记录；实际晚时／周期状态仍待原始时间戳或新计算核验。'
}
p=D/'review_items.json';j=json.loads(p.read_text(encoding='utf-8'));quotes={x['ID']:x['原文'] for x in j['items']}
for item in j['items']:
    if item['ID'] in states:item['当前状态']=states[item['ID']]
assert quotes=={x['ID']:x['原文'] for x in j['items']}
j['latest_temporal_report']='revision/LNS时间推进修复与短验证.md'
p.write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
p=D/'审稿意见逐条对照.md';s=p.read_text(encoding='utf-8')
for ident,state in states.items():
    pattern=r'(### '+re.escape(ident)+r'：[\s\S]*?\*\*当前状态：\*\* )[^\n]*'
    s,n=re.subn(pattern,lambda m:m[1]+state,s,count=1);assert n==1,ident
p.write_text(s,encoding='utf-8')
p=D/'审稿意见逐条任务表.csv';rows=list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
for row in rows:
    if row['ID'] in states:row['当前状态']=states[row['ID']]
with p.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for name in ['需要补充计算算例清单.md','审稿意见逐条对照.md']:
    p=D/name;s=p.read_text(encoding='utf-8')
    p.write_text('> **最终短项及文字核对**：新增LNS时间推进4配置和当前构建Taylor 2配置／120项通过；符号、常数单位、残差定义和图13(a)图注已核对，抛物前缘补了可重建的量纲密度／压力。计算、资料和环境缺项分别保留。\n\n'+s,encoding='utf-8')
p=D/'长时间计算任务清单.md';s=p.read_text(encoding='utf-8')
s=s.replace('这些缺口已单列','另已完成：抛物前缘在明确理想空气气体常数R*=287.05 J/(kg K)下的量纲状态重建，ρ∞*=1.859292×10⁻⁴ kg/m³、p∞*=10.3000 Pa；正文明确它不等于找回历史生产配置。前人方法归属、符号、Sutherland单位、监控范数及图13(a)启动图注等文字项已修正并同步状态。\n\n这些缺口已单列',1)
p.write_text(s,encoding='utf-8')
(D/'final_text_audit.json').write_text(json.dumps(dict(updated_ids=list(states),reviewer_quote_sha256=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest(),reviewer_originals_unchanged=True,dimensional_reconstruction='revision/parabola_dimensional_reconstruction.json',missing_data_not_fabricated=True),ensure_ascii=False,indent=2),encoding='utf-8')
print('Text-only referee items and status records synchronized; no original reviewer quotation changed.')
