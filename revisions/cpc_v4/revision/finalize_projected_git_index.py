"""Refresh small runtime metadata and check the index after bulk staging."""
from pathlib import Path
import json,hashlib,shutil,subprocess,datetime
R=Path(__file__).resolve().parents[1];G=R/'git_sync/LASTFit';DEST=G/'revisions/cpc_v4';C=R/'code/LASTFit_projected_implicit_repair'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def main():
 m=read(G/'verification/cpc_v4/SYNC_SHA256.json');paths=[]
 def cp(p,q):
  q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q);assert sha(p)==sha(q)
  rel=q.relative_to(G).as_posix();m['files'][rel]=dict(sha256=sha(q),bytes=q.stat().st_size);paths.append(rel)
 # This root Markdown file has normal Git text attributes. Store LF so the
 # committed blob and published byte-level manifest agree without exceptions.
 p=G/'CPC_V4_REVISION.md';p.write_bytes(p.read_text(encoding='utf8').encode('utf8'))
 m['files'][p.name]=dict(sha256=sha(p),bytes=p.stat().st_size);paths.append(p.name)
 d=R/'results/cylinder_grid_convergence_20261126'
 controls={n:read(d/n) for n in ['control.json','control_A01_cylinder_G1.json','control_A03_cylinder_G3.json']}
 control_snapshot=dict(captured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),controls=controls,scope='Runtime settings snapshot. Live progress and controller locks remain local.',initial_fine_batch_steps=2,current_fine_batch_steps=controls['control_A03_cylinder_G3.json']['batch_steps'],reason='After positive finite-state checks in the first batches, use ten fine steps per batch to reduce repeated initialization/output.',medium_new_iterations=0)
 p=R/'revision/parallel_runtime_controls_20261127.json';dump(p,control_snapshot);cp(p,DEST/'revision'/p.name)
 for n in ['finalize_projected_git_index.py','write_cylinder_grid_paper_update.py']:cp(R/'revision'/n,DEST/'revision'/n)
 dump(G/'verification/cpc_v4/SYNC_SHA256.json',m);paths.append('verification/cpc_v4/SYNC_SHA256.json')
 subprocess.run(['git','-C',str(G),'-c','gc.auto=0','-c','maintenance.auto=false','add','--',*paths],check=True)
 source=read(C/'IMPLICIT_ROW_MANIFEST.json')['child_source_sha256']
 for rel,h in source.items():
  blob=subprocess.check_output(['git','-C',str(G),'show',':'+rel]);assert hashlib.sha256(blob).hexdigest()==h,rel
 for rel in paths:
  blob=subprocess.check_output(['git','-C',str(G),'show',':'+rel]);assert blob==(G/rel).read_bytes(),rel
 summary=subprocess.check_output(['git','-C',str(G),'diff','--cached','--name-only','-z'])
 print(json.dumps(dict(status='PASS',index_source_files=len(source),staged_changed_files=len([p for p in summary.split(b'\0') if p]),current_fine_batch_steps=controls['control_A03_cylinder_G3.json']['batch_steps']),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
