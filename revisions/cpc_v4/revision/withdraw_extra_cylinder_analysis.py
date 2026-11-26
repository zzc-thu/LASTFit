from pathlib import Path
import json,shutil
R=Path(__file__).resolve().parents[1];D=R/'revision';p=D/'update_pointwise_manuscript.py'
s=p.read_text(encoding='utf-8')
s=s.replace("'Compare_Cp_round3D.png':'cylinder_cp',",'')
a=s.index("change('Figure @ref{fig:cylinder_compare} compares")
b=s.index("change('The first and second pressure derivatives",a)
replacement="""change('The experimental measurements provide an additional graphical reference,',
 'The experimental measurements, reported in the circular-cylinder literature by @citet{Tewfik60} and reproduced by @citet{Zhong98}, provide an additional graphical reference,','R1.9b: experimental source citation only; original comparison and table retained')
"""
s=s[:a]+replacement+s[b:]
s=s.replace('source_based_figure_replacements=10','source_based_figure_replacements=9')
s=s.replace("new_experimental_data_kind='Digitization of nine published figure markers, not a new experiment'","extra_experimental_digitization_in_manuscript=False")
p.write_text(s,encoding='utf-8')
p=D/'plot_pointwise_provenance_figures.py';s=p.read_text(encoding='utf-8')
a=s.index("curves=np.load(");b=s.index("data=np.load(R/'inputs/pointwise_sources/cone/surface_geometry_pressure.npz')",a)
s=s[:a]+s[b:];p.write_text(s,encoding='utf-8')
archive=D/'history/withdrawn_extra_cylinder_analysis';archive.mkdir(exist_ok=True,parents=True)
targets=[D/'digitize_cylinder_experiment.py',R/'inputs/pointwise_sources/cylinder/experiment_via_zhong1998_fig17.csv',
 R/'results/pointwise_short/cylinder_experimental_digitization.json']+list((R/'figures_new/pointwise').glob('cylinder_cp.*'))
for item in targets:
    if not item.exists():continue
    assert item.resolve().is_relative_to(R.resolve())
    dest=archive/item.name;assert dest.resolve().is_relative_to(R.resolve()) and not dest.exists()
    shutil.move(str(item),str(dest))
(archive/'README.md').write_text('# 内部保留，不用于正文\n\n范围核对后，撤回额外数字化实验点及新增实验误差比较。原稿0.147%数值参考比较、原图和原表保持不变；当前正文只按审稿意见补实验文献出处。这里的文件保留审计记录，不纳入当前论文的结论、表格或图形。\n',encoding='utf-8')
p=D/'pointwise_figure_assets.json';j=json.loads(p.read_text(encoding='utf-8'))
j['assets']=[a for a in j['assets'] if not a['stem'].endswith('/cylinder_cp')]
j['cylinder_comparison_restored']=True;p.write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
p=D/'pointwise_figure_contract.json';j=json.loads(p.read_text(encoding='utf-8'))
j['figures']=[a for a in j['figures'] if not a['name'].startswith('cylinder')]
j['cylinder_policy']='Keep original Figure 4(a), numerical 0.147 percent comparison and table; add requested experimental source citation only.'
p.write_text(json.dumps(j,ensure_ascii=False,indent=2),encoding='utf-8')
print('Extra cylinder experiment comparison withdrawn; source records retained internally.')
