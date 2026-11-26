"""Validate two-region preview without claiming improved numerical agreement."""
from pathlib import Path
import sys,json,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from crossvalidate_temperature_panels import physical,topology
from refine_temperature_two_local_regions import source_overlay

OUT=R/'results/temperature_two_local_regions'
FIG=R/'figures_new/short_completion'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    check=json.loads((OUT/'checks.json').read_text(encoding='utf8'))
    meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    common=np.load(OUT/'reference_curves_common_coordinates.npz')
    unchanged=0
    for name,panel in meta['panels'].items():
        oldpanel=parent['panels'][name]
        assert panel['independent_geometry_registration']==oldpanel['independent_geometry_registration']
        assert panel['branch_assignment']==oldpanel['branch_assignment']
        old=np.load(R/oldpanel['native_source_file']);new=np.load(R/panel['native_source_file'])
        assert len(new.files)==len(old.files)==16
        assert topology({k:new[k] for k in new.files},panel['independent_geometry_registration'])['passed']
        for key in old.files:
            e=panel['branch_assignment'][key]
            assert np.array_equal(common[f"{name}_T{e['level']:.2f}_{e['branch']}"],physical(new[key],panel['independent_geometry_registration']))
            if e['level']==4.25:
                rep=next(x for x in meta['local_425_repairs'] if x['reference']==name and x['component']==key)
                assert rep['computed_field_used'] is False
                assert rep['target_is_own_source_shock_not_computed_shock']
                assert rep['new_source_rms_px']<.5 and rep['new_source_rms_px']<rep['old_source_rms_px']
                q=old[key][::-1] if rep['reverse'] else old[key]
                p=new[key][::-1] if rep['reverse'] else new[key]
                n=rep['fit']['unchanged_body_start'];assert np.array_equal(p[-len(q[n:]):],q[n:])
            else:
                assert np.array_equal(new[key],old[key]);unchanged+=1
    assert unchanged==30
    for path,expected in check['source_and_paper_sha256'].items():assert sha(R/path)==expected
    fine_checks=[v for v in check['contour_rendering_checks'] if v['subdivision_pair']==[8,16]]
    assert len(fine_checks)==2 and max(v['max_position_change_R'] for v in fine_checks)<.00025
    source_overlay(meta)
    outputs={}
    for stem in ['cylinder_temperature_threeway_local_review','cylinder_temperature_wall_local_review',
                 'cylinder_temperature_shock_local_review','cylinder_temperature_outlet_local_review']:
        for ext in ['png','pdf','svg']:
            path=FIG/f'{stem}.{ext}';assert path.stat().st_size>1000
            outputs[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1
                    assert all(x in doc[0].get_text() for x in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    check.update(status='PASS_SOURCE_REFIT_AND_DISPLAY_SUBDIVISION_PREVIEW_ONLY',unchanged_reference_components=unchanged,
        export_sha256=outputs,numerical_agreement_not_an_optimisation_target=True,
        paper_replaced=False,source_residual_is_not_a_flow_solution_error=True)
    (OUT/'checks.json').write_text(json.dumps(check,ensure_ascii=False,indent=2),encoding='utf8')
    pointer=dict(preview_only=True,paper_replaced=False,data_directory=str(OUT.relative_to(R)),
        main_preview='figures_new/short_completion/cylinder_temperature_threeway_local_review.png',
        outlet_preview='figures_new/short_completion/cylinder_temperature_outlet_local_review.png',
        wall_preview='figures_new/short_completion/cylinder_temperature_wall_local_review.png',
        shock_preview='figures_new/short_completion/cylinder_temperature_shock_local_review.png',
        source_position_overlay='figures_new/short_completion/temperature_T425_source_entry_correction.png',
        independent_audit=str((OUT/'checks.json').relative_to(R)),
        obscured_intervals_are_inferred_not_independent_validation=True,
        computed_rendering='16-fold tensor-bilinear subdivision, original nodes bit-identical')
    (R/'revision/temperature_figure_current_preview.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2),encoding='utf8')
    wall=next(x for x in check['contour_rendering_checks'] if x['region']=='wall' and x['subdivision_pair']==[1,16])
    shock=next(x for x in check['contour_rendering_checks'] if x['region']=='shock' and x['subdivision_pair']==[1,16])
    report=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>两处温度等值线局部复核</title>
<style>body{{font-family:"Microsoft YaHei",sans-serif;max-width:1000px;margin:32px auto;line-height:1.8}}img{{max-width:100%;height:auto}}table{{border-collapse:collapse}}td,th{{padding:8px;border:1px solid #bbb}}</style>
<h1>近壁与激波侧两处温度等值线复核</h1><p>2026-11-26。仅生成新预览，没有修改论文、计算节点值、源图、几何标定或求解器，没有启动长算。</p>
<h2>最低一级参考线确有一次漏处理</h2>
<p>此前激波侧端点重拟合只覆盖了4.50至7.00，未覆盖4.25。此轮仅重拟合上下半幅的4.25级激波入射段，使用各自的原图笔画和各自原图的激波边界，未使用红色计算曲线。其余30个参考分支以及近壁参考位置保持逐点不变。</p>
<table><tr><th>源图</th><th>旧描线中心RMS/像素</th><th>新描线中心RMS/像素</th></tr>
'''+''.join(f"<tr><td>{r['reference']}</td><td>{r['old_source_rms_px']:.4f}</td><td>{r['new_source_rms_px']:.4f}</td></tr>" for r in meta['local_425_repairs'])+f'''
</table><p>这些数值只评价描线与源图中心读数的一致性，不是数值解误差，也不代表修改后更贴近本文结果。合并入激波笔画的接头仍属于重建。</p>
<img src="../figures_new/short_completion/temperature_T425_source_entry_correction.png">
<h2>计算等值线的单元内显示误差</h2>
<p>用原101×61网格的同一个双线性插值函数，把每个计算单元细分16倍后重新提取等值线；原节点逐值相同，所有插值值保持在原数据范围内，没有高阶平滑、滤波或温度比例变换。8倍与16倍细分的位置变化均小于0.00025R。</p>
<p>原折线显示与16倍细分之间，近壁区域最大位置变化为{wall['max_position_change_R']:.6g}R，外侧激波区域为{shock['max_position_change_R']:.6g}R。近壁显示变化远小于图中间距，不能把剩余差异归因于等值线采样密度。外侧存在可见的单元内表示差异，此轮预览使用细分后的同一双线性插值表示。</p>
<h2>两处预览与剩余差异</h2>
<p>近壁：没有按红线移动参考线。此前近壁黑带中的部分下半幅线段依赖上下图辅助重建，仍不能作为独立定量验证。原图与历史计算结果之间的残余差异不能靠继续修饰描线消除。</p>
<img src="../figures_new/short_completion/cylinder_temperature_wall_local_review.png">
<p>外侧：灰线是本文计算激波，不是参考方法自己的激波。参考等值线应与原图中各自的激波相接，不能强制都接到同一条灰线上。源图自身的激波位置差异和真实计算差异需要分开解释。</p>
<img src="../figures_new/short_completion/cylinder_temperature_shock_local_review.png">
<p>此轮没有证明两处完全吻合，也未把局部描线或绘图检查当作网格收敛验证。进一步判断历史计算误差，应使用已准备的圆柱网格补算并保存残差与原生结果；本轮不启动。</p>
<p>数据与检查：results/temperature_two_local_regions/crossvalidation.json、checks.json、reference_curves_common_coordinates.csv。脚本：refine_temperature_two_local_regions.py、audit_temperature_two_local_regions.py。</p></html>'''
    (R/'revision/温度图两处局部复核与修正.html').write_text(report,encoding='utf8')
    print(json.dumps(dict(status=check['status'],unchanged_components=unchanged,wall_display_max_change_R=wall['max_position_change_R'],shock_display_max_change_R=shock['max_position_change_R']),ensure_ascii=False))

if __name__=='__main__':main()
