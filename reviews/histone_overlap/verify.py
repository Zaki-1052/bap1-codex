# reviews/histone_overlap/verify.py
"""Recount the published audit estimates and check the downloadable review files."""
from pathlib import Path
from xml.etree import ElementTree
from PIL import Image
import sys,re,ast
import numpy as np
import pandas as pd

d=Path(__file__).resolve().parent
def table(name):return pd.read_table(d/name)
print(sys.version,pd.__version__,np.__version__)
for file in d.glob('*.py'):ast.parse(file.read_text())
for file in d.glob('*.md'):
    for link in re.findall(r'\]\(([^)]+)\)',file.read_text()):
        if '://' in link:continue
        assert (file.parent/link.split('#')[0]).exists(),link
for f in d.rglob('*.png'):
    with Image.open(f) as img:img.verify()
for f in d.rglob('*.svg'):ElementTree.parse(f)
for f in d.rglob('*.pdf'):assert f.read_bytes().startswith(b'%PDF-')
print('Scripts, links and figure files checked')
s=table('sources/sampler.tsv')
assert len(s)==100 and s.delta_in_MC_SE.abs().max()<2.20
o=table('comparisons/bp_odds.tsv')
m=s.merge(o,on=['run','query','target'],validate='1:1')
assert len(m)==100
np.testing.assert_allclose(m.archive_log2OR,m.log2OR,atol=1.e-9)
g=table('earlier/genome_counts.tsv')
assert len(g)==64 and (g.recovered_pairs==g.archived_pairs).all()
print('100 recent null means, base-pair effects and 64 earlier full-peak counts verified')
u=table('comparisons/membership.tsv.gz')
e=table('comparisons/effects.tsv')
assert len(e)==456 and not u.duplicated(['series','query','target','row']).any()
tested=0
for (series,q,t),v in u.groupby(['series','query','target']):
    target=e[(e.series==series)&(e['query']==q)&(e.target==t)&e.geometry.eq('cap' if series=='adult' else 'full')]
    for pop,m in [('all',v),('target',v[v.measured]),('reciprocal',v[v.paired])]:
        assert len(m)
        for r in target[target.population==pop].itertuples():
            a=m.label.eq(r.direction)
            b=m.partner_label.eq(r.response) if pop=='reciprocal' else m[r.response].gt(0)
            h,k,j,l=(a&b).sum(),a.sum(),(~a&b).sum(),(~a).sum()
            assert [h,k,j,l]==[r.hits,r.n,r.ref_hits,r.ref_n]
            np.testing.assert_allclose(r.log2OR,np.log2((h+.5)*(l-j+.5)/((k-h+.5)*(j+.5))))
            tested+=1
assert tested==216
sparse=table('comparisons/context.tsv')
assert sparse.status.eq('counts_only').sum()==4
assert sparse[sparse.status.eq('counts_only')][['log2OR','low','high']].isna().all().all()
print('Recounted',tested,'primary estimates from',len(u),'rows. Counts only at sparse context.')
for k in ['adult','development']:
    x=table('figures/'+k+'.tsv')
    for r in x.itertuples():
        if r.unit=='points':
            value=100*(r.a/r.b-r.c/r.d)
        else:
            value=np.log2((r.a+.5)*(r.d-r.c+.5)/((r.b-r.a+.5)*(r.c+.5)))
        np.testing.assert_allclose(r.estimate,value)
        assert r.low<=r.estimate<=r.high
    print(k,len(x),'plotted rows verified')
c=table('controls/identity.tsv')
assert (c.comparison=='same_public_other_reference').sum()==3 and len(c)==83
assert c[c.comparison.str.startswith('Dev')].fraction_unoriented.max()<0.01
assert c[~c.comparison.str.startswith('Dev')].overlap_smaller.min()>.996
assert len(table('controls/libraries.tsv'))==18
print('Fragment check summaries verified')
print('PASS')
