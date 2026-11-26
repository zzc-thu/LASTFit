from pathlib import Path
import zipfile
r=Path(__file__).resolve().parents[1];out=r/'rebuild_source_linux'
assert not out.exists(),'Preserve existing build'
with zipfile.ZipFile(r/'source.zip') as z:
    assert all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in z.namelist())
    z.extractall(out)
print('Source extracted unchanged. MPI interface repair is already present. Linux compilation is not validated.')
