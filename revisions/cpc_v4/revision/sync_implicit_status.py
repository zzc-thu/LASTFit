from pathlib import Path
import csv,hashlib,json,re
R=Path(__file__).resolve().parents[1];D=R/'revision'
for filename in ['需要补充计算算例清单.csv','审稿意见逐条任务表.csv','review_items.json']:
    backup=D/'history/pre_implicit_paper'/filename
    if not backup.exists():backup.write_bytes((D/filename).read_bytes())
status={
 'C01':'完整13配置Taylor回归再次通过780检查；共享算子核心未改，生产幅值／时间独立性仍待完成',
 'C02':'保留25曲线等GCL验收；新增4种真实几何8次零步／68字段MPI对比通过，不是流场网格收敛',
 'C03':'三档新输入已准备，粗网格1/4核零步通过；三档收敛流场和空间误差待长时计算',
 'C04':'三档新输入已准备，粗网格1/4核零步通过；三维收敛流场及历史网格溯源仍待完成',
 'C11':'GMRES和缓存／向量长度／初始化缺陷已修复；13组隐式短验收及3个实际选项拒绝通过；完整基流收敛待长算，多重网格未实现'
}
p=D/'需要补充计算算例清单.csv';rows=list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
for row in rows:
    if row['编号'] in status:row['状态']=status[row['编号']]
with p.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
p=D/'需要补充计算算例清单.md';s=p.read_text(encoding='utf-8')
s=s.replace('| C11 隐式路线适配 | 已定位旧解析几何／近似矩阵路径，未验收 | 独立副本适配DPLUR／MF-GMRES／多重网格，真实残差下降和MPI一致性；通过后再作隐式生产计算 |',
'| C11 隐式路线适配 | 已修复AD-GMRES、本地向量、缓存及初始化；13组短验收／3个实际拒绝检查通过 | 实际基流收敛和大CFL鲁棒性仍待长算；DPLUR保留近似矩阵，多重网格未实现且明确拒绝 |')
s=s.replace('修复源代码为`code/LASTFit_gcl_repair`','当前修复源代码为`code/LASTFit_implicit_repair`')
p.write_text(s,encoding='utf-8')
jpath=D/'review_items.json';j=json.loads(jpath.read_text(encoding='utf-8'))
quotes={x['ID']:x['原文'] for x in j['items']}
updated={
'R1.1b':'共享算子及再生成已核验；完整13配置Taylor回归再次通过780项，新增AD-GMRES精确作用与13组隐式短验收。真实基流和NS/LNS生产响应仍待长算。',
'R1.2a':'GCL／自由来流验收保留，新增真实几何8次零步及68字段1/4核对比；修复球头初始化越界和仿射坐标ghost。论文已同步范围，不以零步检查宣称动态生产网格验证。',
'R1.8':'已修复GMRES真实残差／向量长度／状态缓存问题，13组隐式短测试及3个实际运行选项拒绝通过；多重网格为空框架并明确拒绝。真实隐式基流收敛、优化性能／扩展、Linux验收仍待完成。'
}
for x in j['items']:
    if x['ID'] in updated:x['当前状态']=updated[x['ID']]
assert quotes=={x['ID']:x['原文'] for x in j['items']}
j.update(current_manuscript='output/pdf/manuscript_v4_implicit_revision.pdf',latest_revision_report='revision/隐式路线修复与生产准备报告.md',readiness='native_short_checks_passed_long_production_and_data_requirements_pending')
jpath.write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
p=D/'审稿意见逐条对照.md';s=p.read_text(encoding='utf-8')
for ident,state in updated.items():
    pattern=r'(### '+re.escape(ident)+r'：[\s\S]*?\*\*当前状态：\*\* )[^\n]*'
    s,n=re.subn(pattern,lambda m:m[1]+state,s,count=1);assert n==1,ident
s=s.replace('output/pdf/manuscript_v4_gcl_revision.pdf','output/pdf/manuscript_v4_implicit_revision.pdf')
p.write_text(s,encoding='utf-8')
p=D/'审稿意见逐条任务表.csv';rows=list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
for row in rows:
    if row['ID'] in updated:row['当前状态']=updated[row['ID']]
with p.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(D/'implicit_review_sync.json').write_text(json.dumps(dict(changed_ids=list(updated),reviewer_original_text_unchanged=True,quote_sha256=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest(),long_run_list='revision/长时间计算任务清单.md'),ensure_ascii=False,indent=2),encoding='utf-8')
print('Implicit/long-run action statuses synchronized; reviewer quotations preserved.')
