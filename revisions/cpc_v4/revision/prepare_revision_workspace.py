from pathlib import Path
import re, json, hashlib, shutil, subprocess

root = Path(r'F:\article\博士\cpc\cpc_v4')
old = root.parent / 'cpc_v3'
repo = root.parent / 'LASTFit'
tex_old = old / 'cpc_new_CPCstyle_CPC_v3.tex'
tex_new = root / 'cpc_new_CPCstyle_CPC_v4.tex'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def copy_checked(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        if sha(src) != sha(dst):
            raise RuntimeError(f'Refusing to overwrite a different file: {dst}')
    else:
        shutil.copy2(src, dst)
    assert sha(src) == sha(dst)
    return {'source': str(src), 'target': str(dst.relative_to(root)), 'sha256': sha(dst), 'bytes': dst.stat().st_size}

records = [copy_checked(tex_old, tex_new)]
tex = tex_old.read_text(encoding='utf-8-sig')
images = sorted(set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}', tex)))
for name in images:
    records.append(copy_checked(old/name, root/name))
records.append(copy_checked(old/'manuscript_submission_final.pdf', root/'review'/'manuscript_v3_submission_baseline.pdf'))
records.append(copy_checked(old/'CPC_Submission'/'LASTFit_LaTeX_Source.zip', root/'review'/'LASTFit_LaTeX_Source_v3_baseline.zip'))
records.append(copy_checked(old/'最终检查报告.md', root/'review'/'v3_最终检查报告_历史记录.md'))
records.append(copy_checked(Path(r'C:\Users\zzc\Downloads\review.pdf'), root/'review'/'review_original.pdf'))
head = subprocess.run(['git','-C',str(repo),'rev-parse','HEAD'], capture_output=True, text=True, check=True).stdout.strip()
git_status = subprocess.run(['git','-C',str(repo),'status','--short'], capture_output=True, text=True, check=True).stdout
sources = [p for p in (repo/'src').rglob('*') if p.is_file() and (p.suffix.lower() in ('.f90','.cfg','.md') or p.name == 'Makefile')]
source_checks = [{'path':str(p.relative_to(repo)), 'sha256':sha(p), 'bytes':p.stat().st_size} for p in sorted(sources)]
manifest = {
    'prepared_on':'2026-11-25', 'manuscript_id':'COMPHY-D-26-01220',
    'work_mode':'triage-only; baseline copied, manuscript content unchanged',
    'v3_read_only':True, 'figure_count':len(images), 'copied_files':records,
    'local_code_repository':str(repo), 'local_code_head':head, 'local_code_status':git_status,
    'manuscript_declared_revision':'dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13',
    'submitted_software_archive_version':'AUTHOR_INPUT_NEEDED',
    'source_file_checks':source_checks,
    'warning':'Local code HEAD differs from the revision declared in the manuscript. Confirm the archive actually reviewed before assigning code changes.'
}
(root/'revision'/'baseline_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'copied_files':len(records),'figures':len(images),'source_checks':len(source_checks),'code_head':head,'v3_tex_equals_v4':sha(tex_old)==sha(tex_new)}, ensure_ascii=False))
