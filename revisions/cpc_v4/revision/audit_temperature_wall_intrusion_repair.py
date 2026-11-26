"""Validate level identity, fluid-domain membership and disclosed inference."""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
from crossvalidate_temperature_panels import physical,topology
from refine_temperature_two_local_regions import validate_reference_fluid_domain

OUT=R/'results/temperature_wall_intrusion_repaired'
FIG=R/'figures_new/short_completion'
TAG='wall_intrusion_repaired'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    checks=json.loads((OUT/'checks.json').read_text(encoding='utf8'))
    common=np.load(OUT/'reference_curves_common_coordinates.npz')
    # Regression: the actual previous faulty drawing data must be rejected.
    oldcommon=np.load(R/'results/temperature_two_local_regions/reference_curves_common_coordinates.npz')
    try:
        validate_reference_fluid_domain({k:oldcommon[k] for k in oldcommon.files})
    except ValueError as err:
        assert 'T5.50' in str(err)
        rejected_message=str(err)
    else:
        raise AssertionError('The previously faulty near-wall dataset was not rejected.')
    validate_reference_fluid_domain({k:common[k] for k in common.files})
    radii=[];unchanged=0
    for name,panel in meta['panels'].items():
        before=parent['panels'][name]
        g=panel['independent_geometry_registration']
        assert g==before['independent_geometry_registration']
        assert panel['branch_assignment']==before['branch_assignment']
        new=np.load(R/panel['native_source_file']);old=np.load(R/before['native_source_file'])
        assert len(new.files)==len(old.files)==16
        assert topology({k:new[k] for k in new.files},g)['passed']
        for key in new.files:
            e=panel['branch_assignment'][key];xy=physical(new[key],g)
            assert np.array_equal(common[f"{name}_T{e['level']:.2f}_{e['branch']}"],xy)
            rr=np.hypot(xy[:,0]-1,xy[:,1]);oldxy=physical(old[key],g)
            oldrr=np.hypot(oldxy[:,0]-1,oldxy[:,1])
            assert rr.min()>1.,(name,key,e,float(rr.min()))
            radii.append(dict(reference=name,level=e['level'],branch=e['branch'],
                minimum_radius_before=float(oldrr.min()),minimum_radius_after=float(rr.min())))
            if e['level']==5.5:
                rep=next(v for v in meta['wall_intrusion_repairs'] if v['reference']==name)
                f=rep['fit'];p=new[key][::-1] if rep['reverse'] else new[key]
                q=old[key][::-1] if rep['reverse'] else old[key]
                j=f['unchanged_body_start_index']
                assert np.array_equal(p[-len(q[j:]):],q[j:])
                assert f['inferred_not_independently_measured']
                assert f['CFD_data_used'] is False and f['other_reference_panel_used'] is False
                obs=np.array(f['visible_transition_native_centres']);pred=np.array(f['fitted_transition_native_points'])
                err=np.linalg.norm(pred-obs,axis=1)
                assert err.max()<1.8 and abs(err.max()-f['source_visible_transition_max_px'])<1e-8
                assert f['new_min_radius_over_R']>1.001
                assert f['reconstruction_start_angle_deg']<f['clear_angle_deg']<f['unchanged_body_join_angle_deg']
            else:
                assert np.array_equal(new[key],old[key]);unchanged+=1
    assert unchanged==30 and len(radii)==32
    history=[]
    for stage in ['temperature_crossvalidation','temperature_local_review','temperature_transition_review',
                  'temperature_nearwall_complete','temperature_nearwall_direction','temperature_whole_nearwall']:
        historical=json.loads((R/'results'/stage/'crossvalidation.json').read_text(encoding='utf8'))
        for name,pa in historical['panels'].items():
            key=next(k for k,e in pa['branch_assignment'].items() if e['level']==5.5 and e['branch']=='shock_facing')
            data=np.load(R/pa['native_source_file']);xy=physical(data[key],pa['independent_geometry_registration'])
            history.append(dict(stage=stage,reference=name,level=5.5,
                minimum_radius=float(np.hypot(xy[:,0]-1,xy[:,1]).min())))
    (OUT/'nearwall_trace_history.json').write_text(json.dumps(history,ensure_ascii=False,indent=2),encoding='utf8')
    flawed=json.loads((R/'results/temperature_whole_nearwall/crossvalidation.json').read_text(encoding='utf8'))
    flawed_fit=next(v['fit'] for v in flawed['whole_nearwall_repairs'] if v['reference']=='Kopriva' and v['level']==5.5)
    obsxy=physical(np.array(flawed_fit['direct_native_centres']),flawed['panels']['Kopriva']['independent_geometry_registration'])
    observed_min=float(np.hypot(obsxy[:,0]-1,obsxy[:,1]).min())
    assert observed_min>1.
    for path,expected in checks['source_and_paper_sha256'].items():assert sha(R/path)==expected
    with (OUT/'reference_curves_common_coordinates.csv').open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
    assert any(x['support_kind']=='same_source_adjacent_level_reconstruction' for x in rows)
    for name in ['Kopriva','Zhong']:
        assert any(x['reference']==name and float(x['level'])==5.5 and x['support_kind']=='same_source_adjacent_level_reconstruction' for x in rows)
    exports={}
    for stem in [f'cylinder_temperature_threeway_{TAG}',f'cylinder_temperature_wall_{TAG}',f'cylinder_temperature_shock_{TAG}',f'cylinder_temperature_outlet_{TAG}']:
        for ext in ['png','pdf','svg']:
            path=FIG/f'{stem}.{ext}';assert path.stat().st_size>1000
            exports[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1 and all(s in doc[0].get_text() for s in ['Present','Kopriva','Zhong'])
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            elif ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    checks.update(status='PASS_FLUID_DOMAIN_AND_DISCLOSED_PREFIX_RECONSTRUCTION_PREVIEW_ONLY',
        unchanged_reference_components=unchanged,all_32_reference_paths_outside_solid=True,
        fluid_domain_membership=radii,export_sha256=exports,reference_level_labels_unchanged=True,
        reconstructed_region_not_evidence_of_independent_numerical_agreement=True,
        former_5p50_nearwall_preview_superseded=True,paper_replaced=False,
        old_faulty_dataset_rejected_by_render_guard=True,old_rejection_message=rejected_message,
        source_trace_stage_history=history,
        flawed_fit_direct_observation_min_radius=observed_min,
        identified_failure='Unconstrained near-wall prefix extrapolation entered the solid although direct observations stayed outside it.')
    (OUT/'checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf8')
    pointer=dict(preview_only=True,paper_replaced=False,data_directory=str(OUT.relative_to(R)),
        main_preview=f'figures_new/short_completion/cylinder_temperature_threeway_{TAG}.png',
        wall_preview=f'figures_new/short_completion/cylinder_temperature_wall_{TAG}.png',
        shock_preview=f'figures_new/short_completion/cylinder_temperature_shock_{TAG}.png',
        outlet_preview=f'figures_new/short_completion/cylinder_temperature_outlet_{TAG}.png',
        source_position_overlay='figures_new/short_completion/temperature_T550_solid_intrusion_source_check.png',
        independent_audit=str((OUT/'checks.json').relative_to(R)),
        obscured_intervals_are_inferred_not_independent_validation=True,
        affected_reference_prefix_level=5.5,computed_rendering='Unchanged 16-fold bilinear subdivision; all native computed nodes unchanged')
    (R/'revision/temperature_figure_current_preview.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2),encoding='utf8')
    report='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>5.50级近壁线误入实体：核查与重建</title>
<style>body{font-family:"Microsoft YaHei",sans-serif;max-width:1000px;margin:30px auto;line-height:1.8}img{max-width:100%;height:auto}td,th{border:1px solid #bbb;padding:8px}table{border-collapse:collapse}.note{background:#fff4de;padding:16px}</style>
<h1>5.50级近壁参考线误入实体：核查与重建</h1>
<p>2026-11-26。本轮在cpc_v4中只生成预览与来源记录，未替换论文，未改原始扫描图片、计算场、代码、输入或频率，也未启动计算算例。</p>
<h2>具体错误</h2><p>上一轮检查了像素中心残差与等值线细分，却未检查每一条参考线是否处于流体域，近壁核查不完整。此次发现Kopriva的5.50级线最小r/R约为0.99676，进入圆柱实体。绘图时实体填色和壁面遮住这部分，使参考线看起来从壁面冒出，造成所指出的错位。Zhong同级线也从接近壁面的合并黑带开始，需一并核查。</p>
<p>温度级别整体没有重排：两幅图的5.50级主体曲线及其激波侧对应关系保留。本轮修复的是近壁混并笔画下的接续，不是把整条曲线改成另一个温度级别。进入实体的坐标不能归为可信的数值结果差异。</p>
<p>逐阶段回溯显示：原始交叉核对阶段Kopriva该线最小r/R约1.01285，近壁补段后约1.0028；temperature_whole_nearwall阶段的局部中心线位置修正才降为0.99676。进一步核对该拟合的直接中心观测，其最小r/R仍约1.00321，位于实体之外。具体失效是：靠壁合并黑带内的端点缺少有效观测，而拟合的端点外推没有实体边界约束，最终外推进实体。不能仅凭此断言整级等值线错配。阶段数值保存在nearwall_trace_history.json。</p>
<p>现已在共同绘图入口增加检查：参考线只要进入实体便报错，不能再被壁面填色悄悄遮住。用上一轮的实际错误数据验证会被拒绝，当前修复数据通过；这项回归检查与源图位置残差检查分别保存。</p>
<h2>重建方法和范围</h2><p class="note">原图中壁面与等值线合并的黑带无法直接给出独立中心线。因此修复段是明确标记的推断重建，不是新提取的独立测量，不能用重建后与红线接近来论证计算精度。</p>
<p>每个原图半幅分别处理，只用自身的5.75级相邻曲线以及自身的清晰5.50级笔画。以距离壁面至少6源像素且能辨认独立笔画的位置作为清晰区，在其开始后的6源像素窗口中测量5.50与5.75的壁面法向间隙比，沿同一来源的5.75级形状向上游延续5.50级间隙。用五次过渡接回清晰的原5.50级曲线，保留接点以后的全部原坐标。没有使用红色计算曲线，也没有将另一半幅的形状作为模板。</p>
<table><tr><th>来源</th><th>原最小r/R</th><th>修复后最小r/R</th><th>同源间隙比</th><th>清晰过渡段最大中心残差/像素</th></tr>'''
    for r in meta['wall_intrusion_repairs']:
        f=r['fit'];report+=f"<tr><td>{r['reference']}</td><td>{f['old_min_radius_over_R']:.6f}</td><td>{f['new_min_radius_over_R']:.6f}</td><td>{f['source_gap_fraction']:.6f}</td><td>{f['source_visible_transition_max_px']:.3f}</td></tr>"
    report+='''</table><p>两条5.50级近壁段改变，其余30个参考分支逐点不变；两套原图几何标定和温度级别不变。全部32个参考分支均通过r/R&gt;1的流体域检查，并重新检查了自交和跨级相交。计算图仍使用原数据的16倍双线性单元细分，原始计算节点值和红色曲线的数据来源保持不变。</p>
<img src="../figures_new/short_completion/temperature_T550_solid_intrusion_source_check.png">
<h2>当前近壁预览</h2><img src="../figures_new/short_completion/cylinder_temperature_wall_wall_intrusion_repaired.png">
<p>CSV中以same_source_adjacent_level_reconstruction和same_source_visible_transition区分不可分辨段与过渡段；其余已有推断段仍保持原支持标签。此预览的重建信息尚未写入论文图注，因此本轮不将其替换到投稿PDF中。</p>
<p>复现：repair_temperature_nearwall_solid_intrusion.py；验收：audit_temperature_wall_intrusion_repair.py；数据：results/temperature_wall_intrusion_repaired。</p></html>'''
    (R/'revision/近壁5p50等值线误入实体的修正说明.html').write_text(report,encoding='utf8')
    (OUT/'README_中文.txt').write_text('近壁5.50级线原有一段进入实体，本轮使用各自原图的相邻5.75级和清晰5.50级笔画推断重建。重建段不属于独立测量，不能用于误差评价。其余30参考分支、计算场、原图和论文均不改变。完整说明见revision/近壁5p50等值线误入实体的修正说明.html。',encoding='utf8')
    print(json.dumps(dict(status=checks['status'],unchanged_components=unchanged,minimum_radius_after=min(v['minimum_radius_after'] for v in radii)),ensure_ascii=False))

if __name__=='__main__':main()
