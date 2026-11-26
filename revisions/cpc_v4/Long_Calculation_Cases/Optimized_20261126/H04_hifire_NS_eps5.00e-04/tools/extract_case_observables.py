"""Export native Float32 appended-raw VTS wall/outer data without inferred times.
Uses only the Python standard library; records exported global indices alongside
physical coordinates. Does not remove pole ghosts or periodic duplicates by guess.
"""
from pathlib import Path
import argparse,array,csv,hashlib,json,re,struct,sys
def piece(path):
    raw=path.read_bytes();m=re.search(br'<AppendedData\s+encoding="raw">\s*_',raw)
    assert m,'Only native appended-raw VTS supported'
    head=raw[:m.start()].decode('utf-8');base=m.end()
    assert 'LittleEndian' in head and 'UInt64' in head
    ext=list(map(int,re.search(r'<Piece\s+Extent="([^\"]+)"',head)[1].split()))
    dims=[ext[2*i+1]-ext[2*i]+1 for i in range(3)];n=dims[0]*dims[1]*dims[2]
    fields={}
    for match in re.finditer(r'<DataArray\b([^>]+)>',head):
        attrs=dict(re.findall(r'(\w+)="([^\"]*)"',match[1]))
        if 'offset' not in attrs:continue
        assert attrs['type']=='Float32',attrs
        off=base+int(attrs['offset']);length=struct.unpack_from('<Q',raw,off)[0]
        a=array.array('f');a.frombytes(raw[off+8:off+8+length])
        if sys.byteorder!='little':a.byteswap()
        name=attrs.get('Name','XYZ');fields[name]=a
    # The coordinate DataArray can have a nonstandard Name; identify by 3*N.
    xyz=next(a for a in fields.values() if len(a)==3*n)
    return ext,dims,fields,xyz
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('pvts',type=Path)
    ap.add_argument('--out',type=Path,required=True);ap.add_argument('--time',type=float,required=True,
        help='Actual integration timestamp from the run record, never a guessed frame interval')
    args=ap.parse_args();assert not args.out.exists(),'Do not overwrite earlier extraction'
    args.out.mkdir(parents=True)
    text=args.pvts.read_text();paths=re.findall(r'<Piece\b[^>]*Source="([^\"]+)"',text)
    assert paths
    rows=[];sources=[];seen={}
    for name in paths:
        f=args.pvts.parent/name;ext,dim,fields,xyz=piece(f);ni,nj,nk=dim
        sources.append(dict(file=name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        keys=[k for k in ['Rho','U','V','W','P','T','Rho_pert','P_pert','T_pert'] if k in fields]
        for k in range(nk):
            for i in range(ni):
                for j,tag in [(0,'wall'),(nj-1,'outer')]:
                    idx=i+ni*(j+nj*k);key=(ext[0]+i,ext[2]+j,ext[4]+k)
                    vals={n:fields[n][idx] for n in keys}
                    row=dict(time=args.time,surface=tag,global_i=key[0],global_j=key[1],global_k=key[2],
                             x=float(xyz[3*idx]),y=float(xyz[3*idx+1]),z=float(xyz[3*idx+2]),**vals)
                    if key in seen:
                        assert row==seen[key], 'Overlapping exported pieces disagree'
                    else:rows.append(row);seen[key]=row
    headers=['time','surface','global_i','global_j','global_k','x','y','z']+sorted(set().union(*(r.keys() for r in rows))-set(['time','surface','global_i','global_j','global_k','x','y','z']))
    with (args.out/'wall_outer.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=headers);w.writeheader();w.writerows(rows)
    (args.out/'provenance.json').write_text(json.dumps(dict(source=str(args.pvts),timestamp=args.time,pieces=sources,
        precision='Native VTS Float32; do not use these fields to claim double-precision residuals',
        scope='Wall/outer exports only. Inspect geometric duplicates before physical integration. No FFT/frequency processing.'),indent=2),encoding='utf-8')
    print(len(rows),'wall/outer points exported')
if __name__=='__main__':main()
