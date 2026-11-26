from pathlib import Path
import json,re
R=Path(__file__).resolve().parents[1]
folders=[Path(r'F:/其他/vadition case/sinM6A1/sinM6A1_non'),Path(r'I:/Result/UNSF_para_pert'),Path(r'I:/Result/RESU')]
records=[]
for folder in folders:
    indices=sorted(folder.glob('*.pvts'))
    item=dict(folder=str(folder),index_count=len(indices))
    if indices:
        path=indices[-1];s=path.read_text(encoding='utf-8',errors='replace')
        whole=re.search('WholeExtent="([^"]+)"',s).group(1);source=re.search('Source="([^"]+)"',s).group(1)
        first=folder/source
        with first.open('rb') as f:header=f.read(5000).split(b'<AppendedData')[0].decode('utf-8',errors='replace')
        item.update(index=str(path),whole_extent=[int(v) for v in whole.split()],pieces=len(re.findall('<Piece',s)),
         fields=re.findall('Name="([^"]+)"',header),first_piece=str(first),first_piece_bytes=first.stat().st_size)
    records.append(item)
(R/'results/pointwise_short/archived_fields_probe.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(records,ensure_ascii=True,indent=2))
