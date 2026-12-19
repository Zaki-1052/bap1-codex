# reviews/strand_audit/verify.py
"""Confirm links, logged sources, site counts, and redundant calculations across outputs."""
import hashlib,re
from pathlib import Path
from collect import np,pd,tab,K,A,IDS
from models import features

for md in Path('.').glob('*.md'):
    links=re.findall(r'\]\(([^)]+)\)',md.read_text())
    local=[v for v in links if not v.startswith('https://')]
    for v in local:assert Path(v).exists(),(md,v)
    print(md,len(local),'local links')
for path in sorted(Path('.').glob('*.py')):
    if path.stem=='verify': continue
    log=Path('logs',path.stem+'.log').read_text()
    assert log.strip().endswith('exit=0') and hashlib.sha256(path.read_bytes()).hexdigest() in log
    print(path,'ok')
counts=tab('results/counts.tsv')
assert np.all(counts.covered==counts.plus+counts.minus)
assert counts.groupby('sample').cg.sum().eq(11779965).all()
assert len(counts)==4*19 and counts['both'].le(counts[['plus','minus']].min(axis=1)).all()
print(counts.drop(columns='max_depth').groupby('sample').sum(numeric_only=True))
def read(key):
    return tab('results/'+key+'.tsv')
r=read('reconciliation')
assert abs(r.error).max()<4e-10
print('Agreement with primary analyst',abs(r.error).max())
x=read('effects').query('group=="gain" and score=="A" and model=="joint" and measurement in ["both","single"]')
for row in x.itertuples():
    pair=str(row.pair)
    measure=row.measurement
    vals=[read('matching').query('pair==@pair and measure==@measure and score=="A" and spec=="joint" and weight=="none"'),
          read('ordinal').query('pair==@pair and kind==@measure and design=="ordinal"'),
          read('context').query('pair==@pair and measure==@measure and metric=="joint"')]
    for df in vals:
        for field in ['estimate','se','lo','hi']:
            np.testing.assert_allclose(df[field].item(),getattr(row,field),atol=1e-10)
    print(row.pair,row.measurement,row.estimate,row.lo,row.hi)
for key in ['effects','contrasts','context','matching','ordinal','signs','coverage']:
    f=read(key)
    assert np.isfinite(f[['estimate','lo','hi']]).all().all()
    assert ((f.lo<=f.estimate)&(f.estimate<=f.hi)).all()
    print(key,len(f))
print('Retained bytes',sum(p.stat().st_size for p in K.glob('*npz')))
