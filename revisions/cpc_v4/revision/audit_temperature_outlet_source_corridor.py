"""Source-position and spline continuity audit of the whole-U preview."""
from pathlib import Path
import sys,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,'F:/article/博士/cpc/cpc_v3_work_materials_20261011/figure_revision/python_packages')
sys.path.insert(0,str(R/'revision'))
import numpy as np
import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from extract_temperature_full_reference import basis
from review_blue_outlet_on_source import deriv
from crossvalidate_temperature_panels import physical,topology

OUT=R/'results/temperature_outlet_source_corridor'
FIG=R/'figures_new/short_completion'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    meta=json.loads((OUT/'crossvalidation.json').read_text(encoding='utf8'))
    parent=json.loads((R/meta['parent_crossvalidation']).read_text(encoding='utf8'))
    repairs={(x['reference'],x['component']):x for x in meta['whole_outlet_repairs']}
    common=np.load(OUT/'reference_curves_common_coordinates.npz')
    records=[];unchanged=0
    for name,panel in meta['panels'].items():
        g=panel['independent_geometry_registration']
        assert g==parent['panels'][name]['independent_geometry_registration']
        new=np.load(R/panel['native_source_file'])
        old=np.load(R/parent['panels'][name]['native_source_file'])
        assert len(new.files)==16 and topology({k:new[k] for k in new.files},g)['passed']
        for key in new.files:
            e=panel['branch_assignment'][key]
            assert np.array_equal(physical(new[key],g),common[f"{name}_T{e['level']:.2f}_{e['branch']}"])
            if (name,key) not in repairs:
                assert np.array_equal(new[key],old[key]);unchanged+=1;continue
            r=repairs[name,key];f=r['fit']
            k=np.array(f['source_knots']);co=np.array(f['source_controls']);L=f['source_length']
            tt=np.linspace(1e-6,L-1e-6,12000)
            q=basis(tt,k)@co;dt=deriv(tt,k,order=1)@co
            sig=np.sign(dt[:,0][abs(dt[:,0])>.03])
            assert int(np.sum(sig[1:]!=sig[:-1]))==1
            assert np.linalg.norm(dt,axis=1).min()>.1
            assert np.max(q[:,0]-g['outlet_shear']*q[:,1]-g['outlet_intercept'])<.03
            obs=np.array(f['native_observations']);ot=np.array(f['observation_parameters'])
            direct=np.array(f['direct_observation_mask'],bool)
            err=np.linalg.norm(basis(ot,k)@co-obs,axis=1)
            assert err[direct].max()<1.9 and np.quantile(err[direct],.95)<1.3
            assert abs(float(err[direct].max())-f['direct_source_max_pixels'])<1e-9
            end=deriv(np.array([L-1e-6]),k,order=1)@co
            vx=(end[0,0]-g['outlet_shear']*end[0,1])/g['x_pixels_per_radius']
            vy=(g['flow_axis_slope']*end[0,0]-end[0,1])/g['y_pixels_per_radius']
            angle=float(np.degrees(np.arctan2(abs(vy),abs(vx))))
            assert angle<.001 and f['equality_max']<1e-7
            assert f['whole_turn_in_fit'] and f['fairing_derivative_order']==3
            assert not f['end_curvature_prescribed'] and not f['horizontal_piece_attached']
            assert not f['computed_field_used']
            head=np.linspace(f['head_monotone_start_t'],L-1e-6,10000)
            d=deriv(head,k,order=1)@co
            assert (f['head_monotone_sign']*(d[:,1]-g['flow_axis_slope']*d[:,0])).min()>-1e-5
            curve=new[key][::-1] if r['reverse'] else new[key]
            ends=curve[[0,-1]] if r['branch']=='inner_return' else curve[-1:]
            ferr=np.max(abs(ends[:,0]-g['outlet_shear']*ends[:,1]-g['outlet_intercept']))
            assert ferr<1e-7
            if r['branch']!='inner_return':
                before=old[key][::-1] if r['reverse'] else old[key]
                n=f['unchanged_body_prefix_points']
                assert np.array_equal(curve[:n],before[:n])
            records.append(dict(reference=name,level=e['level'],max_native_centre_residual_px=float(err[direct].max()),
                rms_native_centre_residual_px=float(np.sqrt(np.mean(err[direct]**2))),
                outlet_head_y_over_R=float(physical(ends[-1:],g)[0,1]),
                full_local_interval_px=L,normal_angle_deg=angle,frame_error_px=float(ferr),
                whole_turn_single_C2_spline=True,outlet_curvature_not_forced_zero=True,
                endheight_source_model_rms_px=f['source_endheight_fit_rms_pixels']))
    assert len(records)==8 and unchanged==24
    guards=json.loads((R/'results/temperature_outlet_source_review/checks.json').read_text(encoding='utf8'))['source_and_paper_sha256']
    for path,expected in guards.items():assert sha(R/path)==expected,path
    # Plot original and revised source overlays at identical scale within each
    # row. No computed contour appears on this source-position diagnostic.
    im=np.array(Image.open(R/'inputs/reference_comparison/zhong1998_figure16.png').convert('L'))
    fig,axs=plt.subplots(2,2,figsize=(9.4,7.2),constrained_layout=True)
    for row,name in enumerate(['Kopriva','Zhong']):
        z=np.load(R/meta['panels'][name]['native_source_file'])
        for col in [0,1]:
            ax=axs[row,col]
            ax.imshow(im,cmap='gray',interpolation='nearest')
            if col:
                for r in meta['whole_outlet_repairs']:
                    if r['reference']!=name:continue
                    p=z[r['component']]
                    ax.plot(p[:,0],1280-p[:,1] if name=='Kopriva' else p[:,1],color='#00a5dc',lw=.75)
            ax.set_xlim((242,361) if name=='Kopriva' else (230,348))
            ax.set_ylim((438,352) if name=='Kopriva' else (952,849))
            ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
            ax.set_title(name+': '+('original source' if not col else 'whole-segment source tracing'),fontsize=12)
    overlay=FIG/'temperature_outlet_source_corridor_original_overlay.png'
    fig.savefig(overlay,dpi=230);plt.close(fig)
    # Preserve the inference labels from preceding near-wall stages, and label
    # the user's terminal normal condition explicitly in the new CSV.
    csvpath=OUT/'reference_curves_common_coordinates.csv'
    with csvpath.open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
    for row in rows:
        rep=repairs.get((row['reference'],row['component']))
        if rep is None:continue
        fit=rep['fit'];arr=np.load(R/meta['panels'][row['reference']]['native_source_file'])[row['component']]
        qi=len(arr)-1-int(row['point']) if rep['reverse'] else int(row['point'])
        n=fit['unchanged_body_prefix_points'];t=(qi-n)*fit['source_length']/max(1,len(arr)-n-1)
        if qi<n:row['support_kind']='inherited_source_body'
        elif t>=fit['head_monotone_start_t']:row['support_kind']='source_faired_user_normal_condition'
    with csvpath.open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    exports={}
    for stem in ['cylinder_temperature_threeway_outlet_source_corridor_preview',
                 'cylinder_temperature_threeway_outlet_source_corridor_outlet',
                 'cylinder_temperature_wall_outlet_source_corridor','cylinder_temperature_shock_outlet_source_corridor']:
        for ext in ['png','pdf','svg']:
            path=FIG/f'{stem}.{ext}';assert path.stat().st_size>1000
            exports[str(path.relative_to(R))]=sha(path)
            if ext=='pdf':
                with fitz.open(path) as doc:
                    assert len(doc)==1
                    text=doc[0].get_text()
                    assert all(x in text for x in ['Present','Kopriva','Zhong'])
                    assert 'Pale:' not in text
                    for block in doc[0].get_text('blocks'):assert fitz.Rect(block[:4]) in doc[0].rect
            if ext=='svg':assert '<text' in path.read_text(encoding='utf8')
    report=dict(status='PASS_SOURCE_POSITION_AND_SPLINE_CHECKS_PREVIEW_ONLY',whole_turn_checks=records,
        unchanged_components=unchanged,source_and_paper_sha256=guards,export_sha256=exports,
        source_overlay=str(overlay.relative_to(R)),computed_values_modified=False,paper_replaced=False,
        source_metrics_are_digitisation_only=True,near_coincidence_not_an_acceptance_target=True,
        obscured_intervals_are_reconstructed_not_measured=True,three_legend_methods_only=True,
        existing_nearwall_reconstruction_retained_and_disclosed=True,
        user_outlet_normal_condition_not_a_measured_reference_derivative=True)
    (OUT/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    manifest=json.loads((OUT/'preview_manifest.json').read_text(encoding='utf8'))
    manifest.update(status=report['status'],source_audit='checks.json',source_overlay=str(overlay.relative_to(R)))
    (OUT/'preview_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    pointer=dict(preview_only=True,paper_replaced=False,data_directory=str(OUT.relative_to(R)),
        main_preview=str((FIG/'cylinder_temperature_threeway_outlet_source_corridor_preview.png').relative_to(R)),
        outlet_preview=str((FIG/'cylinder_temperature_threeway_outlet_source_corridor_outlet.png').relative_to(R)),
        source_position_overlay=str(overlay.relative_to(R)),independent_audit=str((OUT/'checks.json').relative_to(R)),
        obscured_intervals_are_inferred_not_independent_validation=True)
    (R/'revision/temperature_figure_current_preview.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2),encoding='utf8')
    (OUT/'README_中文.md').write_text('''# 出口整段原图复核预览

本轮重新拟合上下半幅各4段出口回转线：包括回转前清晰段、整个回转及出口头部。统一使用源图像素和既有独立几何标定，不使用红色计算曲线作为拟合目标。采用三阶导数公平化，保留C2连续；出口近似正交条件仍是用户指定的重建条件，但取消了出口曲率强制为零，避免集中弯折后接平段。最后35像素清晰柱读数用于源图末端位置估计，文字、并线及边框遮挡段不称为直接测量。

仅显示Present、Kopriva、Zhong三种方法。三组的位置差异不是优化目标：原图支持的差异保留，不能人为逐线平移到红线。checks.json内像素残差仅说明描线与源图中心读数的一致性，不是数值误差或实验不确定度。先前近壁处跨上下半幅推断的缺失段仍是重建，不能作为独立参考验证；CSV保留支持类型。

仅生成新预览及原图叠加核对。论文LaTeX/PDF、计算场、原始参考图片均保持校验值不变。未启动任何计算算例。
''',encoding='utf8')
    print(json.dumps(dict(status=report['status'],checks=records),ensure_ascii=False))

if __name__=='__main__':main()
