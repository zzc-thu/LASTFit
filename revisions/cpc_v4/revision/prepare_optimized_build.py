from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=R/'code/LASTFit_portability_repair/tools/build_windows.ps1'
t=p.read_text(encoding='utf8').replace("BuildName='build_checked'","BuildName='build_optimized_R18'")
t=t.replace("'/Od'","'/O2','/fp:precise'").replace(",'/check:bounds'",'')
(p.parent/'build_optimized.ps1').write_text(t,encoding='utf8')
print('Prepared O2/fp:precise build script, production sources unchanged.')
