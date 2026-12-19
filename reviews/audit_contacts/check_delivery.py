# reviews/audit_contacts/check_delivery.py
"""Cross-check report data on a downloaded copy."""
from pathlib import Path
import re,sys
import numpy as np
import pandas as pd
from PIL import Image
from xml.etree import ElementTree

p=Path(__file__).resolve().parent
def read(name):
    if name.endswith('membership.tsv.gz'):
        return pd.read_table(p/name,dtype={'invariant':'boolean'})
    return pd.read_table(p/name)
def main():
    print(sys.version,pd.__version__,np.__version__)
    for f in [*p.glob('*.md'),*p.glob('loops/*.md')]:
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text()):
            if '://' in link:continue
            assert (f.parent/link.split('#')[0]).exists(),(f.name,link)
    print('all local links resolved')
    for f in p.rglob('*.png'):
        with Image.open(f) as im:im.verify()
    for f in p.rglob('*.svg'):ElementTree.parse(f)
    for f in p.rglob('*.pdf'):assert f.read_bytes().startswith(b'%PDF-')
    a=read('live/verified.tsv')
    moved=a[a.original_path!=a.live_path]
    assert len(moved)==12 and moved.archived_sha256.eq(moved.live_sha256).all()
    assert read('live/comparison.tsv')['size'].sum()==10233
    draws=read('test_space.tsv')
    assert draws.n.sum()==59928 and draws.inside.sum()==1409
    z=pd.concat([pd.read_table(g) for g in (p/'prefix_checks').glob('*_*.tsv')])
    assert len(z)==320 and z.discrepancy_SE.abs().max()<4.
    assert z.loc[(z.study=='loops')&(z['mode']=='fullpeak'),'sign_change'].sum()==12
    print('source snapshot, R sampler and archived means verified')
    table=read('replacement/estimates.tsv')
    raw=read('replacement/membership.tsv.gz')
    assert not raw.duplicated(['assay','chrom','start','end']).any()
    for v in table.itertuples(index=False):
        mk,s=v.query.split('_')
        u=raw[raw.assay.eq(mk)]
        q=u[s].astype(bool)
        b=u['hit_'+v.target].astype(bool)
        assert q.sum()==v.n and (~q).sum()==v.comparison_n
        assert (q&b).sum()==v.hits and ((~q)&b).sum()==v.comparison_hits
        np.testing.assert_allclose(np.log2((v.hits+.5)*(v.comparison_n-v.comparison_hits+.5)/(v.n-v.hits+.5)/(v.comparison_hits+.5)),v.log2OR)
    assert (table.archived_log2OR*table.log2OR<0).groupby(table.panel).sum().to_dict()=={'1C':3,'2E':7}
    print('verified all',len(table),'revised cells from',len(raw),'unique records')
    assert len(read('abc_checks/elements.tsv.gz'))==35777
    assert len(read('abc_checks/genes.tsv.gz'))==13749
    assert (p/'verify_astra.log').read_text().strip().endswith('PASS')
    assert len(read('anchor_checks/correlations.tsv'))==9
    print('ABC and independent calculations checked')
    for age in ['adult','P13']:
        log=(p/f'native_{age}.log').read_text()
        tests=re.findall(r'Validation \S+ \d+ \S+ (\d+) differences 0 largest 0',log)
        assert len(tests)==18 and sum(map(int,tests))==6*(38053 if age=='adult' else 38854)
        assert log.strip().endswith('PASS')
    assert len(read('loops/calls.tsv'))==8
    assert len(read('loops/associations.tsv'))==168
    diag=read("loops/ranking_diagnostic.tsv")
    samples=read("loops/ranking_draws.tsv.gz")
    strata=read("loops/ranking_strata.tsv")
    for d in diag[diag.measure.eq("n_hit")].itertuples(index=False):
        g=strata[strata.age.eq(d.age)&strata.match.eq(d.match)]
        x=samples[samples.age.eq(d.age)&samples.match.eq(d.match)].n_hit
        assert g.hits.sum()==d.actual and len(x)==d.draws and g.n.sum()==d.n
        assert int((x>=d.actual).sum())==d.n_at_least
        np.testing.assert_allclose(g.expected.sum(),d.expected)
        np.testing.assert_allclose(np.quantile(x,[.025,.975]),[d.lo,d.hi])
    print("resolution diagnostic validated against 60,000 stratified reassignments")
    print('native counts and refit outputs checked')
    print('PASS')
if __name__=='__main__':main()
