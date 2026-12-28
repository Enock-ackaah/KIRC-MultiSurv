"""Static checks only; not an R parser or statistical reproducibility test."""
from pathlib import Path
import csv, hashlib, re
root=Path(__file__).resolve().parents[1]
rows=list(csv.DictReader((root/'config/script_manifest.csv').open()))
assert len(rows)==44
assert len({r['stage'] for r in rows})==44
assert all(r['stage'] in {x['stage'] for x in rows} for r in csv.DictReader((root/'config/source_reconciliation.csv').open()) if r['stage']!='21E_duplicate')
assert {'01','02','03','04','05','06','07','08','09A','11','12','17','20','22'} <= {r['stage'] for r in rows}
def balance(s):
    stack=[]; quote=None; comment=False; escape=False
    for i,c in enumerate(s):
        if c=='\n' and comment: comment=False
        if comment: continue
        if quote:
            if escape: escape=False
            elif c=='\\': escape=True
            elif c==quote: quote=None
            continue
        if c=='#': comment=True; continue
        if c in ('"', "'", '`'): quote=c; continue
        if c in '([{': stack.append((c,i))
        elif c in ')]}':
            if not stack or stack.pop()[0] != dict(zip(')]}','([{'))[c]:
                return f'unmatched {c} at offset {i}'
    return f'unclosed {quote or stack[-1]}' if quote or stack else None
for r in rows:
    p=root/r['file']; b=p.read_bytes(); s=b.decode()
    assert hashlib.sha256(b).hexdigest()==r['portable_sha256'],p
    assert not re.search(r'[A-Za-z]:[/\\\\]Users[/\\\\]',s,re.I),p
    assert not re.search(r'\bfile\.choose\s*\(',s),p
    assert 'USERPROFILE' not in s,p
    error=balance(s)
    assert error is None,(p,error)
    assert not re.search(r'\bTCGA-[A-Z0-9]{2}-[A-Z0-9]{4}\b',s.replace('TCGA-XX-XXXX','')),p
for p in [* (root/'scripts').rglob('*.R'),* (root/'tests').rglob('*.R'),* (root/'examples').rglob('*.R')]:
    error=balance(p.read_text())
    assert not error,(p,error)
files=sorted((root/'reference_results').glob('*.csv'))
assert len(files)==8
ref={r['file']:r['sha256'] for r in csv.DictReader((root/'config/reference_manifest.csv').open())}
assert set(ref)=={p.name for p in files}
for p in files:
    assert hashlib.sha256(p.read_bytes()).hexdigest()==ref[p.name]
for p in files:
    assert not re.search(r'\bTCGA-[A-Z0-9]{2}-[A-Z0-9]{4}\b',p.read_text()),p
tab={r['model']:r for r in csv.DictReader((root/'reference_results/Table02_Comparative_Model_Performance.csv').open())}
for k,c,ibs in [('10A_clinical_ridge_cox','0.8095','0.1170'),
                ('11_original_transformer','0.8091','0.1170'),
                ('14A_full_S12','0.8189','0.1190')]:
    assert tab[k]['harrell_C'].startswith(c)
    assert tab[k]['IBS_0_to_5yr'].startswith(ibs)
assert not list(root.rglob('*.rds'))
assert not list(root.rglob('*.pt'))
print(f'PASS: {len(rows)} analysis scripts, hashes, delimiter checks, local-path and identifier screening, {len(files)} aggregate CSVs. Not an R runtime test.')
