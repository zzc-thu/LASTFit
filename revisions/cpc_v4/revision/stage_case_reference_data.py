"""Add existing reference data to each reduced case; never run a solver."""
from pathlib import Path
import json,sys,shutil
R=Path(__file__).resolve().parents[1];P=R/'Long_Calculation_Cases/Required_20261126'
sys.path.insert(0,str(R/'tools'));import case_tools as ct
m=json.loads((P/'cases_manifest.json').read_text(encoding='utf-8'))
for item in m['cases']:
    p=P/item['case_id'];ct.verify(p)
    if item['case_id'].startswith('A'):
        source=R/'inputs/pointwise_sources/cylinder'
        files=[source/'Zhong.dat',source/'span.dat',R/'review/citation_sources/tewfik1960_crossref.json',R/'inputs/reference_comparison/zhong1998_figure16.png',R/'inputs/reference_comparison/zhong1998_figure16_provenance.json']
        files += [R/'inputs/reference_reextraction'/n for n in ['kopriva_cylinder_heatflux.npz','kopriva_fig8_extraction_manifest.json','kopriva1994_page21.png']]
        files += [R/'results/temperature_comparison_full/manifest.json',R/'results/temperature_comparison_full/extraction_manifest.json',R/'results/temperature_comparison_full/reference_vector_segments.npz']
        note='Zhong.dat为原数值压力参考，span.dat为历史本方法曲线，均不改作实验数据。补入Kopriva图8的谱方法热流及8个可辨认实验点：各数值曲线按各自驻点热流归一化，实验点采用原谱方法驻点尺度；不是绝对热流误差或实验不确定度。温度取Zhong图16下半幅全部14级可辨线段，与计算场共用完整空间范围；混并黑带不按计算值补画，仅作定性比较；新三网格仍须独立验收。'
    elif item['case_id'].startswith('B'):
        source=R/'inputs/pointwise_sources/parabola'
        files=[source/n for n in ['P_Surface_Zhong.dat','P_Shock_Zhong.dat','W_surface_Zhong.dat','W_Shock_Zhong.dat']]
        note='这些是既有Zhong稳态参考曲线。NS/LNS响应验证首先使用同一份新验收基流、网格、窗口与站位，不以这些稳态曲线冒充新的非定常响应参考。'
    else:
        source=R/'inputs/pointwise_sources/cone'
        files=[source/n for n in ['Lee_P_S_Zhu.dat','Wind_P_S_Zhu.dat']]
        files += [R/'inputs/reference_reextraction'/n for n in ['li2008_figure3.png','li2008_reextraction_manifest.json','li2008_resolution_fit_manifest.json','li2008_resolution_curves.npz','Li2008_fig3_leeward_resolution_fit.csv','Li2008_fig3_windward_resolution_fit.csv']]
        files += [R/'results/primary_reference_comparisons/cone_primary_pressure_comparison.csv']
        for name in ['Lee_P_S_Li.dat','Wind_P_S_Li.dat','cone_windward_minus_leeward.csv']:
            legacy=p/'reference'/name
            if legacy.exists():
                target=p/'reference/history/withdrawn_coarse_digitization'/name
                target.parent.mkdir(parents=True,exist_ok=True)
                assert target.resolve().is_relative_to(p.resolve()) and not target.exists()
                legacy.rename(target)
        note='当前Li参考为原图3实线独立标定和逐线重建后的resolution曲线；空心圆属于另一shock-fitting程序，未混用。Zhu为历史本方法曲线，非当前修复版收敛解。61个站位为插值评价网格，不是61个独立测点。history中的旧粗采样及18.42%差值已撤回，不得用于新验收。计算曲线未滤波；没有把读图分辨率当作实验不确定度。'
    records={}
    for src in files:
        assert src.is_file(),src
        dst=p/'reference'/src.name
        if dst.exists() and ct.sha(src)!=ct.sha(dst):
            assert dst.suffix=='.json','Changed reference arrays must be explicitly restaged'
            history=p/'reference/history/previous_metadata'/dst.name
            history.parent.mkdir(parents=True,exist_ok=True)
            if not history.exists():shutil.copy2(dst,history)
            shutil.copy2(src,dst)
        elif not dst.exists():shutil.copy2(src,dst)
        records[src.name]=dict(source=str(src.relative_to(R)),sha256=ct.sha(src))
    (p/'reference/README_参考数据.md').write_text('# 已有参考数据与适用范围\n\n'+note+'\n\n文件来源及哈希见provenance.json。本轮未产生新的流动计算结果。\n',encoding='utf-8')
    (p/'reference/provenance.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
    (p/'files.sha256.json').write_text(json.dumps({f.relative_to(p).as_posix():ct.sha(f) for f in sorted(p.rglob('*')) if f.is_file() and f.name!='files.sha256.json'},ensure_ascii=False,indent=2),encoding='utf-8')
    ct.verify(p)
print('Reference data staged and hashes reverified for11 cases; no MPI/solver/pilot launched.')
