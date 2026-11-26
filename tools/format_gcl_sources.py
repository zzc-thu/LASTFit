from pathlib import Path
src=Path(__file__).resolve().parents[1]/'src'
for name in ['Unified_Primal.f90','Shared_GCL.f90','Shared_GCL_Maps.f90','Calculate_Jaco.f90']:
    result=[]
    for line in (src/name).read_text(encoding='utf-8').splitlines():
        while len(line)>125 and not line.lstrip().startswith('!'):
            cuts=[i+1 for i,c in enumerate(line[:119]) if c==',']
            if not cuts:
                cuts=[i for i,c in enumerate(line[:119]) if c==' ' and i>20]
            assert cuts,(name,line)
            cut=cuts[-1];result.append(line[:cut]+' &');line='      & '+line[cut:].lstrip()
        result.append(line)
    (src/name).write_text('\n'.join(result)+'\n',encoding='utf-8')
