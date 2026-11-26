"""Read-only clean view and frozen pre-GCL manuscript snapshot."""
from pathlib import Path
import hashlib, json, re

ROOT = Path(__file__).resolve().parents[1]
SNAP = ROOT / 'revision/history/pre_gcl_paper'

def argument(s, start):
    assert s[start] == '{'
    n, i = 1, start + 1
    while n:
        if s[i] == '{' and s[i-1] != '\\': n += 1
        elif s[i] == '}' and s[i-1] != '\\': n -= 1
        i += 1
    return s[start+1:i-1], i

def clean(s):
    out, i = [], 0
    while i < len(s):
        m = re.match(r'\\(revdel|rev)\{', s[i:])
        if m:
            a, end = argument(s, i + len(m[0]) - 1)
            if m[1] == 'rev': out.append(clean(a))
            i = end
        elif s.startswith(r'\begin{revision}', i): i += len(r'\begin{revision}')
        elif s.startswith(r'\end{revision}', i): i += len(r'\end{revision}')
        else: out.append(s[i]); i += 1
    return ''.join(out)

if __name__ == '__main__':
    SNAP.mkdir(parents=True, exist_ok=True)
    files = ['cpc_new_CPCstyle_CPC_v4.tex',
             'output/pdf/manuscript_v4_text_revision.pdf',
             'revision/逐字修订对照.html', 'revision/delivery_manifest.json',
             'revision/术语与尺度约定.md', 'revision/需要补充计算算例清单.md']
    manifest = {}
    for name in files:
        p = ROOT / name
        if not p.exists(): continue
        dest = SNAP / p.name
        if not dest.exists(): dest.write_bytes(p.read_bytes())
        manifest[name] = hashlib.sha256(dest.read_bytes()).hexdigest()
    (SNAP/'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
    src = (SNAP/'cpc_new_CPCstyle_CPC_v4.tex').read_text(encoding='utf-8')
    (SNAP/'clean.tex').write_text(clean(src), encoding='utf-8')
    print(json.dumps(manifest, ensure_ascii=False, indent=2))
