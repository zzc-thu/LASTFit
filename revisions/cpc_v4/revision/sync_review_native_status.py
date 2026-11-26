"""Synchronize action statuses without altering any reviewer quotation."""
from pathlib import Path
import csv,hashlib,json,re
R=Path(__file__).resolve().parents[1]; D=R/'revision'; H=D/'history/pre_gcl_paper'
statuses={
'R1.1b':'共享生产NS/LNS原函数、出口／极轴及本机AD再生成已完成；13组原生Taylor及实际入口检查通过。论文第4.1节已写入证据；遗留隐式近似路线及生产物理验证不在本次验收内。',
'R1.1d':'已补判据并写入第4.1节真实Taylor结果及附录C；附录D给出实际保守时空度量。',
'R1.1e':'算子Taylor已通过13配置／780检查；独立参考仅用于基态对照，未冒称独立参考逐扰动Taylor。至少三幅值生产响应标度及时间独立性仍待C05/C06。',
'R1.1f':'正文与源码已同步平方根平滑、空间常量全域p范数LF上界及其MPI切线；一阶／五阶原生检查通过。修复版生产耗散／幅相影响待补算。',
'R1.1g':'原生三维极轴算子与1/2/4核通信检查通过；真实非轴对称HIFiRE三维LNS—NS生产响应仍待C07。',
'R1.2':'新增几何度量的三档解析细化，不能替代物理粘性流场收敛；C03/C04仍待完成。',
'R1.2a':'保守时空度量、共享原函数及切线已修复；25曲线、2直角、4一阶及4时间步入口检查通过。第4.1节及附录D已写入结果与范围，不扩展为完全离散积分守恒。',
'R1.6':'压力尺度、目标压力及ALE相对Mach分支已核实修复；共享NS/LNS、零压差／松弛／透传原生检查通过，正文公式已更新。真实基流、反射及壁压幅相敏感性仍待C09。',
'R1.8':'Windows Intel Fortran/MPI检查构建与原生算子试验已完成并写入复现章节；Linux干净构建、隐式生产收敛、同精度性能和扩展测试仍待完成。'
}
paths=[D/'review_items.json',D/'审稿意见逐条对照.md',D/'审稿意见逐条任务表.csv']
for p in paths:
    q=H/p.name
    if not q.exists():q.write_bytes(p.read_bytes())
j=json.loads(paths[0].read_text(encoding='utf-8-sig'))
quotes={x['ID']:x['原文'] for x in j['items']}
for x in j['items']:
    if x['ID'] in statuses:x['当前状态']=statuses[x['ID']]
j.update(mode='native-operator-and-GCL-verified-manuscript-updated',readiness='native_operator_and_geometry_passed_production_evidence_pending',current_manuscript='output/pdf/manuscript_v4_gcl_revision.pdf',latest_revision_report='revision/论文同步修订说明_GCL.md')
assert quotes=={x['ID']:x['原文'] for x in j['items']}
paths[0].write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
s=paths[1].read_text(encoding='utf-8')
s=s.replace('共有20个主要行动项、11个次要行动项。已完成首轮文本修订；各项状态如下，并与CSV任务表同步。计算、代码修复和原图片后处理仍待完成，本轮不生成声称全部完成的英文回复信。','共有20个主要行动项、11个次要行动项。共享算子、出口／极轴、GCL及原生验证已完成，并已同步修订论文；物理生产补算、遗留隐式路线及原图片相关审稿要求仍待完成。下列当前状态与JSON／CSV同步，不能将局部验收视为全部审稿要求已解决。最新PDF为`output/pdf/manuscript_v4_gcl_revision.pdf`，详见[本轮论文说明](论文同步修订说明_GCL.md)。')
for ident,state in statuses.items():
    pattern=r'(### '+re.escape(ident)+r'：[\s\S]*?\*\*当前状态：\*\* )[^\n]*'
    s,n=re.subn(pattern,lambda m:m[1]+state,s,count=1)
    assert n==1,ident
paths[1].write_text(s,encoding='utf-8')
rows=list(csv.DictReader(paths[2].open(encoding='utf-8-sig',newline='')))
for row in rows:
    if row['ID'] in statuses:row['当前状态']=statuses[row['ID']]
with paths[2].open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
out=dict(changed_status_ids=list(statuses),reviewer_quotations_unchanged=True,original_quote_sha256=hashlib.sha256(json.dumps(quotes,ensure_ascii=False,sort_keys=True).encode()).hexdigest(),complete_reviewer_request=False)
(D/'review_native_status_sync.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(out,ensure_ascii=False))
