# research/reviews/synthesis_activity/code/common.py
"""Load the local count matrix and map the prior fixed weights by indexed coordinates."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy import stats

D = Path(__file__).resolve().parents[1]
R = Path(os.environ.get('RESEARCH', D.parents[1]))
O = D/'results'
HIST = R/'investigations/nuclear/results'
AUDIT = R/'reviews/opus_audit/astra_timing/results'
AGE = ['P12','adult']
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def load():
    x = pd.read_parquet(O/'matrix.parquet')
    m = pd.read_csv(O/'libraries.tsv', sep='\t')
    assert m['sample'].is_unique and len(x)==121396 and len(m)==38
    assert x.chrom.nunique()==19 and x[['panel','source_index']].duplicated().sum()==0
    return x,m


def labels(m):
    """Early and adult arm definitions in investigations/nuclear/temporal_split.py."""
    return np.where(m.age=='P12', m.date=='2024-12-06',m.date.str.startswith('2025')).astype(int)


def counts(x,m,outer=False):
    return x[[n+('_outer' if outer else '') for n in m['sample']]].to_numpy(float)


def per_million(x,m,outer=False):
    return counts(x,m,outer)*1e6/m.total.to_numpy()


def scaled(a):
    a = np.array(a, float)
    if (a<0).any() or not np.isfinite(a).all() or a.sum()<=0:
        raise ValueError('invalid weights')
    return a/a.sum()


def clean8(x):
    return ~((x.chrom=='chr8')&(x.center>=30_000_000-10_000)&(x.center<72_000_000+10_000)).to_numpy()


def prior_weights(x):
    """Map original groups and balance choices. Key fields identify study and control arms."""
    atlas = x[x.panel=='lineage']
    assert atlas.source_index.is_unique and x.index.equals(pd.RangeIndex(len(x)))
    lookup = pd.Series(atlas.index.to_numpy(),index=atlas.source_index)
    def mapped(h,cols):
        row = lookup.loc[h.source_index].to_numpy()
        assert np.array_equal(h.center,x.iloc[row].center) and np.array_equal(h.chrom,x.iloc[row].chrom)
        assert h.source_index.is_unique
        w = np.zeros((len(x),2))
        w[row] = h[cols].to_numpy()
        assert np.allclose(w.sum(axis=0),1) and (w>=0).all() and not (w.min(axis=1)>0).any()
        return w[:,0],w[:,1]
    which = x.panel=='frank'
    yield ('FrankPeaks','raw',-1,-1), (scaled(which&(x.label=='Late')),scaled(which&(x.label=='Early')))
    ext = pd.read_parquet(HIST/'history_weights.parquet')
    for (ref,model), h in ext[ext.model.isin(['all_measured','raw'])].groupby(['target','model']):
        yield (ref,model,-1,-1), mapped(h,['w_high','w_low'])
    sw = pd.read_parquet(HIST/'temporal_split_weights.parquet')
    for (ref,model,c,h), g in sw[sw.model.isin(['study_chromatin','study_both'])].groupby(['target','model','c','h']):
        if model=='study_chromatin' and h==1:
            continue   # h only chooses the control DNA pools, unused with this specification
        yield (ref,model,c,h), mapped(g,['high','low'])


def log_ratio(n,a,b):
    return np.log2((a@n)/(b@n))


def contrast(y,m):
    """Collection-specific intercepts. Balanced material gives the ordinary difference of means."""
    design = np.column_stack([m.genotype.eq('mut'),pd.get_dummies(m.date)]).astype(float)
    beta,_,rank,_ = np.linalg.lstsq(design, y, rcond=None)
    df = len(y)-rank
    e = y - design@beta
    se = np.sqrt(((e**2).sum()/df)*np.linalg.inv(design.T@design)[0,0])
    half = se*stats.t.ppf(.975,df)
    return dict(delta=beta[0],se=se,df=df,lo=beta[0]-half,hi=beta[0]+half)


def write(rows,filename):
    d = pd.DataFrame(rows)
    d.to_csv(O/filename,sep='\t',index=False,float_format='%.11g')
    return d
