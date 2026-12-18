# investigations/architecture/code/stream_check.py
"""Read a completed streaming checkpoint without modifying running inputs."""
from common import *
def run():
    archive=np.load(W/'stream_current.npz')
    table=pd.read_csv(W/'stream_current.tsv',sep='\t').set_index('id')
    f=read('cells.tsv.gz').set_index('id')
    ref=np.load(W/'published.npz')
    assert np.array_equal(ref['ids'],archive['ids']) and np.array_equal(ref['ids'],f.index)
    selected=f.index.isin(table.index)
    y=archive['colors'][selected]
    base=ref['colors'][selected]
    diff=np.abs(y-base)
    idx=np.nanargmax(diff,axis=1)
    print('compared',len(table),'cells',np.isfinite(base).sum(),'scores')
    print('missing flags mismatched',np.sum(np.isnan(base)!=np.isnan(y)), 'discrepancies >1e-12',np.sum(diff>1e-12),'max',np.nanmax(diff))
    print('same rows',np.sum(np.nanmax(diff,axis=1)<=1e-12))
    z0=table.join(f)
    print('ULC error and depth discrepancy')
    print((z0.cis10m/z0.cis10k-z0.ultra).abs().describe())
    print((z0.unisex-z0.pairs).describe())
    print(z0.groupby('pool').size())
    for k,g in z0.groupby('pool'):
        assert archive[k].sum()==g.unisex.sum()
if __name__=='__main__':run()
