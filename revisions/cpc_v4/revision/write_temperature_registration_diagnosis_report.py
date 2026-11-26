"""Produce an evidence-limited Chinese diagnosis report and integrity checks."""
from pathlib import Path
import sys,json,csv,html,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from crossvalidate_temperature_panels import physical

OUT=R/'results/temperature_registration_diagnosis'
FIG=R/'figures_new/short_completion'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    d=json.loads((OUT/'diagnosis.json').read_text(encoding='utf8'))
    m=json.loads((R/'results/temperature_outlet_source_corridor/crossvalidation.json').read_text(encoding='utf8'))
    table=[]
    for level in [5.25,5.,4.75,4.5]:
        row=dict(level=level)
        for name in ['Kopriva','Zhong']:
            p=m['panels'][name]
            rep=next(x for x in m['whole_outlet_repairs'] if x['reference']==name and x['level']==level)
            z=np.load(R/p['native_source_file']);q=z[rep['component']]
            q=q[::-1] if rep['reverse'] else q
            base=p['independent_geometry_registration']
            candidate=next(x['registration'] for x in d['geometry'][name]['geometry_only_candidate_maps'] if x['name']=='all_clear_centres')
            row[name+'_y']=float(physical(q[-1:],base)[0,1])
            row[name+'_clear_centre_candidate_y']=float(physical(q[-1:],candidate)[0,1])
        current=row['Kopriva_y']-row['Zhong_y']
        alternative=row['Kopriva_clear_centre_candidate_y']-row['Zhong_clear_centre_candidate_y']
        field=next(x for x in d['computed_outlet_profile']['crossings'] if x['level']==level)
        row.update(Present_y=max(field['computed_outlet_crossings_y_over_R']),
            existing_reference_gap_R=current,clear_centre_candidate_gap_R=alternative,
            gap_removed_by_geometry_model_R=current-alternative,
            fraction_removed_by_geometry_model=(current-alternative)/current)
        table.append(row)
    with (OUT/'outlet_position_decomposition.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]));w.writeheader();w.writerows(table)
    def thtd(headers,rows):
        return '<table><thead><tr>'+''.join('<th>'+html.escape(str(s))+'</th>' for s in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table>'
    geo=[]
    for name,g in d['geometry'].items():
        mm=g['existing_registration'];cand=next(x for x in g['geometry_only_candidate_maps'] if x['name']=='all_clear_centres')
        geo.append([name,f"{mm['x_pixels_per_radius']:.3f}",f"{mm['y_pixels_per_radius']:.3f}",
            f"{g['current_wall_rms_px']:.3f}",f"{cand['all_clear_wall_rms_px']:.3f}"])
    parts=['''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>出口等值线：坐标标定与整段位置诊断</title>
<style>body{max-width:1080px;margin:32px auto;padding:0 22px;font-family:"Microsoft YaHei",sans-serif;line-height:1.75;color:#222}h1{font-size:25px}h2{font-size:19px;margin-top:30px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{border:1px solid #ccc;padding:7px;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#f2f4f6}img{width:100%;height:auto}code{font-family:Consolas,monospace} .note{background:#f3f6fa;border-left:4px solid #48759b;padding:14px}a{color:#185ac8}@media print{body{margin:0;max-width:none}img{max-height:185mm;object-fit:contain}table{page-break-inside:avoid}}</style>
<h1>出口等值线：坐标标定、级别对应与整段位置诊断</h1><p>2026-11-26。本轮仅诊断：不重画参考线、不改变红色计算场、不替换论文或源代码。</p>
<div class="note"><b>目前可以确认：</b>未发现上下半幅坐标互用、反射符号错误或温度级别错配。旧几何标定的模型选择会贡献一小部分间距，但消除不了主要差异。差异在出口前的可辨原始笔画中已经存在，不能只归因于末端插值。<br><b>尚不能确认：</b>剩余差异究竟来自两种原始数值解、出版图拼接/局部缩放，还是扫描并线读图偏差；仅凭这张低分辨率扫描图无法分离这三项。</div>
<h2>1. 直接核对原文与温度级别</h2>
<p>本地原文印刷页693给出圆柱流动条件，印刷页694图16图注明确：上半幅来自Kopriva的谱方法，下半幅为Zhong的五阶迎风激波拟合结果，网格80×60。印刷图例对应温度范围4.25至7.50、间隔0.25。下半幅字符5、4、3、2分别对应5.25、5.00、4.75、4.50，不能把字符本身当温度值。</p>
<p>分别核对上半幅的7.0、6.0、5.0文字锚点，以及下半幅上述四个字符位置，最邻近的相应曲线均与现有级别一致。两幅各16个提取分支、14个温度级别；4.75与4.50各有单独的内侧回转分支。原始提取到当前预览的级别分配未改变。</p>
<p>另核对了来源版本：本机另存的Kopriva ICASE 94-73是1994年的多域扩展报告，不能用其中的温度图直接替代Zhong图16所引用的1993年单域结果。1993年文献条目可见<a href="https://ntrs.nasa.gov/api/citations/19940012007/downloads/19940012007.pdf">NASA目录中的AIAA Journal 31(7), 1235–1242记录</a>；1994年多域报告可见<a href="https://ntrs.nasa.gov/api/citations/19950010852/downloads/19950010852.pdf">NASA原报告</a>。本轮没有混用不同版本的温度图。</p>
<h2>2. 坐标公式和全壁面标定</h2>
<p>共同横坐标为(x−x<sub>n</sub>)/R；驻点轴为y/R=0；圆柱壁面满足(X−1)²+Y²=1，出口为X=1。上半幅的1280−y像素反射已用原始未反射图逐点复核，物理坐标差小于10<sup>−12</sup>；坐标正逆变换误差小于10<sup>−9</sup>源像素。没有发现反射或原点符号错误。</p>''']
    parts.append(thtd(['原图半幅','横向像素/R','纵向像素/R','既有壁面RMS/像素','仅清晰中心点重标定RMS/像素'],geo))
    parts.append('''<p>上下两半原图的纵向半径像素数相差约3.08%，横向相差约3.28%。这不是把同一套比例误用于两图：原图本身在上下两部分的绘制/扫描尺度不同。若强制两幅使用相同的纵向半径像素数，清晰壁面的RMS残差会增至约2.87、2.90源像素，明显劣于当前约0.46、0.38源像素。因此不能为让等值线靠近而强制统一像素比例。</p>
<p>另外使用全体清晰壁面笔画中心、上游/下游子集、奇数/偶数列各自重新拟合，只用几何特征、不使用任何温度曲线或红色计算结果。局部子集有的不能通过留出壁面检验，未纳入敏感性总结。旧方法还含有内缘加固定笔画半宽的模型，纯清晰中心点替代标定用于检验这项模型选择的影响。</p>
<img src="../figures_new/short_completion/temperature_registration_geometry_diagnosis.png" alt="原图壁面标定与全壁面残差">
<h2>3. 出口间距中有多少可由标定解释</h2><p>以下纵坐标均在出口X=1处读取。只将同一批源像素曲线换用纯清晰壁面中心点的替代标定，不对曲线做平移、局部变形、重新平滑或靠近红线的拟合。候选标定只用于诊断，没有替换默认参考数据。</p>''')
    parts.append(thtd(['T/T∞','Present y/R','Kopriva y/R','Zhong y/R','既有蓝绿间距/R','替代标定后间距/R','标定模型可解释部分/R'],
        [[f"{x['level']:.2f}",f"{x['Present_y']:.5f}",f"{x['Kopriva_y']:.5f}",f"{x['Zhong_y']:.5f}",f"{x['existing_reference_gap_R']:.5f}",f"{x['clear_centre_candidate_gap_R']:.5f}",f"{x['gap_removed_by_geometry_model_R']:.5f}"] for x in table]))
    parts.append(f'''<p>纯中心点替代标定仅使上述间距减少约{min(x['gap_removed_by_geometry_model_R'] for x in table):.4f}–{max(x['gap_removed_by_geometry_model_R'] for x in table):.4f}R，约占原间距的{100*min(x['fraction_removed_by_geometry_model'] for x in table):.0f}%–{100*max(x['fraction_removed_by_geometry_model'] for x in table):.0f}%；仍有约{min(x['clear_centre_candidate_gap_R'] for x in table):.4f}–{max(x['clear_centre_candidate_gap_R'] for x in table):.4f}R。因此，标定模型有贡献，但不能解释大部分出口间距。</p>
<h2>4. 检查整段位置，排除“只是末端被拉平”</h2>
<p>并未只读出口端点。逐一比较了回转后的X=0.6、0.7、0.8、0.9、0.95、1.0站位（仅在两幅均有相应分支时比较），并沿原始激波侧分支在15°至88°的共同壁面法线方向读取交点。相同温度的多次交点分别保留，避免把内侧回转支和外侧支混为一条。</p>
<p>以5.25级为例：蓝绿线在X=0.7的纵向差仅约0.0003R，X=0.8约0.0043R，X=0.9约0.0097R，到出口约0.0152R。5.00级也表现为上游接近、出口附近逐渐分开。这是局部走向/位置差异，不能通过一组曲线整体平移修正。</p>
<p>还直接读取了两幅原图中孤立黑色笔画的中心，完全不使用当前样条坐标作为纵向读数。在X=0.95，5.00级和4.75级的上下图差分别约0.0173R、0.0153R。这里仅在相邻清晰源列间做短距离线性站位插值；遮挡或两笔合并的区域不作为孤立中心读数。出口端点的差异因此不是末端插值凭空产生的。</p>
<img src="../figures_new/short_completion/temperature_registration_position_diagnosis.png" alt="整段差异与坐标标定敏感性">
<p>上图误差棒仅表示通过壁面检查的几何拟合变体造成的坐标敏感性范围，既不是实验不确定度，也不是读图统计置信区间。</p>
<h2>5. 用原始笔画像素独立复核</h2>
<p>下面直接把原图像素通过既有几何变换显示到同一物理坐标。上半幅反射后与下半幅共享相同显示范围。没有骨架提取、描线或末端平滑。第三面板将上图原始黑色笔画着蓝色、下图笔画着绿色，与未改变的红色计算等值线叠加。只改变诊断图的显示颜色，未修改源图片。边框和数字也属于原始像素，不应误认作等值线。</p>
<img src="../figures_new/short_completion/temperature_registration_raw_pixel_overlay.png" alt="原始像素共同坐标叠加">
<p>整幅曲线的同坐标原始像素叠加：</p>
<img src="../figures_new/short_completion/temperature_registration_raw_fullfield_overlay.png" alt="整幅原始像素共同坐标叠加">
<h2>6. 本轮结论和后续处理边界</h2>
<p>已排除当前坐标公式、上下反射和温度级别错配这几类明显错误。旧标定的几何模型选择可解释少量间距。主要剩余差异已定位到原图近壁出口局部的等值线相对于各自壁面的排布，而不是只有最后几像素的接头。合并笔画、图像拼接/缩放、局部扫描变形和原始数值解差异仍无法完全区分；这并不等于已经确认两种数值方法存在相同大小的真实流场误差。</p>
<p>因此，本轮不再把“消除间距”作为描线优化目标，也没有继续平滑末端。若要进一步确定真实数值差异，需要出版前的矢量图、可辨率更高的独立原图或原始流场数据；当前位图适合定性比较，不能凭此强制三组参考线重合。现有原始图像、参考曲线、论文LaTeX/PDF、历史计算场及旧频率数据均未改变，长算未启动。</p>
<p>复现脚本：<code>diagnose_temperature_coordinate_registration.py</code>、<code>plot_temperature_registration_native_overlay.py</code>；数据：<code>results/temperature_registration_diagnosis/diagnosis.json</code>与同目录CSV。径向交点表分别保存原始提取与当前预览；旧的近壁重建部分不应被当成独立参考测量。</p>
</html>''')
    path=R/'revision/出口等值线坐标标定与整段位置诊断.html'
    path.write_text('\n'.join(parts),encoding='utf8')
    assert len(d['printed_label_checks'])==7
    assert all(v['assigned_level']==v['printed_value'] for v in d['printed_label_checks'])
    assert all(g['current_wall_rms_px']<.6 for g in d['geometry'].values())
    assert all(.01<row['clear_centre_candidate_gap_R']<.02 for row in table)
    assert all(x['inverse_roundtrip_max_px']<1e-9 for x in d['geometry'].values())
    for name,expected in d['frozen_sha256'].items():assert sha(R/name)==expected
    outputs={}
    for stem in ['temperature_registration_geometry_diagnosis','temperature_registration_position_diagnosis',
                 'temperature_registration_raw_pixel_overlay','temperature_registration_raw_fullfield_overlay']:
        p=FIG/(stem+'.png');assert p.stat().st_size>1000;outputs[str(p.relative_to(R))]=sha(p)
        pdf=FIG/(stem+'.pdf')
        if pdf.exists():
            with fitz.open(pdf) as doc:
                assert len(doc)==1
                for b in doc[0].get_text('blocks'):assert fitz.Rect(b[:4]) in doc[0].rect
            outputs[str(pdf.relative_to(R))]=sha(pdf)
    checks=dict(status='PASS_COORDINATE_AND_POSITION_DIAGNOSTIC_ONLY',
        word_level_manuscript_revision_not_applicable_no_manuscript_changes=True,
        no_reference_curves_or_registrations_modified=True,computed_field_and_paper_hashes_unchanged=True,
        printed_level_checks=7,frozen_sha256=d['frozen_sha256'],artifact_sha256=outputs,
        report_sha256=sha(path),outlet_position_decomposition=table,
        numerical_vs_image_reproduction_origin_still_unresolved=True,
        plot_whiskers_are_geometry_sensitivity_only=True)
    (OUT/'checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(status=checks['status'],report=str(path),outlet_position_decomposition=table),ensure_ascii=False))

if __name__=='__main__':main()
