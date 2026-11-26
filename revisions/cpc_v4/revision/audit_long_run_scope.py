"""Read-only local-result audit; no solver or historical postprocessing is run."""
from pathlib import Path
import json, re, hashlib
from datetime import datetime

R = Path(__file__).resolve().parents[1]
out = R / 'results/remaining_archive_probe'
inventory = json.loads((out / 'F3D_and_local_LASTFit_outputs.json').read_text(encoding='utf-8'))
records = []
for item in inventory:
    folder = Path(item['folder'])
    masters = sorted(folder.glob('*.pvts'))
    if not masters:
        continue
    picked = list(dict.fromkeys([masters[0], masters[-1]]))
    for master in picked:
        raw = master.read_bytes()
        s = raw.decode('utf-8', errors='replace')
        match = re.search(r'WholeExtent="([^"]+)"', s)
        ext = list(map(int, match.group(1).split())) if match else None
        records.append({
            'master': str(master), 'master_count_in_folder': len(masters),
            'master_sha256': hashlib.sha256(raw).hexdigest(),
            'saved_extent': ext,
            'saved_shape': [ext[i+1]-ext[i]+1 for i in (0,2,4)] if ext else None,
            'extent_is_not_automatically_physical_grid': True,
            'first_piece': (re.findall(r'Source="([^"]+)"',s) or [None])[0],
        })
(out / 'F3D_master_extent_checks.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
for x in records:
    if 'LNSResults' in x['master'] or 'RESU_unsteady' in x['master']:
        print(x['master'], x['saved_shape'], x['master_count_in_folder'])
print('masters_checked',len(records))
