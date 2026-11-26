"""Cache only compiler/runtime path variables, never the full environment."""
from pathlib import Path
import os,json
R=Path(__file__).resolve().parents[1];p=R/'tmp/intel_runtime_environment.json'
keys=['PATH','LIB','LIBPATH','INCLUDE','I_MPI_ROOT','MKLROOT','ONEAPI_ROOT','IFORT_COMPILER24','IFORT_COMPILER23','FI_PROVIDER_PATH','INTEL_DEV_REDIST']
v={k:os.environ[k] for k in keys if k in os.environ}
assert 'I_MPI_ROOT' in v and 'PATH' in v
p.write_text(json.dumps(v,ensure_ascii=False),encoding='utf8')
print('Selected Intel runtime path variables cached privately; no environment values printed.')
