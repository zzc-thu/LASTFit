"""I/O-only fix: preserve final steady solution when convergence precedes export."""
from pathlib import Path
import json,hashlib,shutil,difflib
R=Path(__file__).resolve().parents[1];P=R/'code/LASTFit_portability_repair';H=R/'revision/history/pre_final_steady_checkpoint_20261126';H.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=P/'src/main.f90';before=p.read_bytes();needle=b'!  call OutputResults(0_ik)';assert needle in before
shutil.copy2(p,H/'main.f90')
for build in ['build_clean','build_optimized_R18']:
 q=P/build/'SFSolver.exe'
 if q.exists():shutil.copy2(q,H/(build+'_SFSolver.exe'))
nl=b'\r\n' if b'\r\n' in before else b'\n'
after=before.replace(needle,b'  ! Save final steady state even if convergence occurs between periodic exports.'+nl+b'  if(AnalysisType == Steady_NS_Analysis) call OutputResults(0_ik)')
p.write_bytes(after)
parent=P/'portability_parent.json';m=json.loads(parent.read_text(encoding='utf8'));m['changes'].append('src/main.f90');m['additional_io_change']='Always save final steady checkpoint; time-domain NS/LNS outputs, forcing and mathematical operators unchanged';m['additional_io_change_sha256']=sha(p);parent.write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf8')
record=dict(type='steady final checkpoint I/O only',before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=sha(p),primal_or_AD_math_changed=False,unsteady_frames_frequency_fft_changed=False,requires_terminal_export_test=True,source='code/LASTFit_portability_repair/src/main.f90')
(R/'revision/final_steady_checkpoint_patch.json').write_text(json.dumps(record,indent=2),encoding='utf8')
(R/'revision/final_steady_checkpoint.patch').write_text(''.join(difflib.unified_diff(before.decode('utf8').splitlines(True),after.decode('utf8').splitlines(True),fromfile='before/src/main.f90',tofile='after/src/main.f90')),encoding='utf8')
print('Steady final-output patch prepared; original source and binaries preserved.')
