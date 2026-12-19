# investigations/polycomb/code/side_evidence.py
"""Common library- and chromosome-level estimators for the matched side comparisons."""
from anchors import *
from scipy.stats import t
from itertools import product

def fixed_weights(extra=False):
    q=read(TAB/'side_weights.tsv.gz')
    q=q[q.driver.eq('k36me2')&q.frac.eq(.25)].copy()
    q['scope']=q.model.map({'local':'complete','extended':'extended','unadjusted':'raw'})
    a=read(TAB/'side_refit_weights.tsv.gz')
    a=a[a.scope.isin(['within_gene','normal','nonoverlap','held','no_new'])]
    if extra:
        extended=read(TAB/'side_adjusted_weights.tsv.gz')
        df=pd.concat([q,a,extended])
    else:df=pd.concat([q,a])
    assert not df.duplicated(['landmark','scope','region']).any()
    assert df.scope.notna().all()
    return {k:v.set_index('landmark')[['left','right']] for k,v in df.groupby(['scope','region'])}

def chromosome_draws(chrom):
    labels,codes=np.unique(chrom,return_inverse=True)
    n=len(labels)
    if n<5:raise ValueError(f'Too few chromosomes for regional interval, n={n}')
    if n==5:
        a=np.array(list(product(range(n),repeat=n)))
        w=np.column_stack([(a==i).sum(axis=1) for i in range(n)])
    else:w=np.random.default_rng(878839).multinomial(n,np.ones(n)/n,size=3000)
    def draw(y):
        tmp=np.zeros((n,y.shape[1]))
        np.add.at(tmp,codes,y)
        return w@tmp
    return draw

def paired_weights(landmarks,w,eligible):
    assert landmarks.is_unique and w.index.is_unique and w.index.isin(landmarks).all()
    a=w.reindex(landmarks).fillna(0.).to_numpy()
    np.testing.assert_allclose(a.sum(axis=0),[.5,.5])
    use=a.sum(axis=1)>0
    mask=use&eligible
    retained=a[mask].sum()
    if retained<=0:return mask,None,dict(n0=use.sum(),n=0,support=0.,ess=0.)
    b=a[mask]/retained
    stats=dict(n0=use.sum(),n=mask.sum(),support=retained,ess=1/np.sum(b.sum(axis=1)**2))
    return mask,b,stats

def bounds(x):
    n=len(x)
    if n<2:return np.nan,np.nan
    m=x.mean();half=t.ppf(.975,n-1)*x.std(ddof=1)/np.sqrt(n)
    return m-half,m+half

def welch4(groups,signs):
    if min(map(len,groups))<2:return (np.nan,np.nan)
    effect=sum(a.mean()*s for a,s in zip(groups,signs,strict=True))
    v=np.array([a.var(ddof=1)/len(a) for a in groups])
    if v.sum()==0:return np.nan,np.nan
    df=v.sum()**2/np.sum(v**2/(np.array(list(map(len,groups)))-1))
    half=t.ppf(.975,df)*np.sqrt(v.sum())
    return effect-half,effect+half

def effect(v,boot=None):
    # Libraries are controls first, then mutants. Each condition contributes one mean.
    c,m=np.split(v,2)
    diff=m-c
    low,high=bounds(diff)
    a,b=welch4((c,m),(-1,+1))
    out=dict(n_per_group=len(c),estimate=float(diff.mean()),low=low,high=high,unpaired_low=a,unpaired_high=b,
             ctrl=c.mean(),mut=m.mean(),min_cross=m.min()-c.max(),max_cross=m.max()-c.min())
    if boot is not None:
        x,y=np.split(boot,2,axis=1)
        d=(y-x).mean(axis=1)
        assert np.isfinite(d).all()
        out['chr_low'],out['chr_high']=np.quantile(d,[.025,.975])
    return out

def oriented(w,v):
    # Return contributions from left or right for the high-K36 and low-K36 side respectively.
    # When the two sides have equal signal, they cancel exactly, regardless of selection.
    left,right=w.T
    h=left[:,None]*v[:,0]+right[:,None]*v[:,1]
    l=right[:,None]*v[:,0]+left[:,None]*v[:,1]
    return h,l

def population_contrast(z,h,l,fn,statistic='difference',pseudo=.25):
    # z has one row per region, h and l assign a high and low group weight to that row.
    # Useful for the distinct between-site comparison. Some rows may carry both weights
    # because the groups are averaged across splits of the H3K36 measurements.
    a=h[:,None];b=l[:,None]
    assert np.isfinite(z).all()
    np.testing.assert_allclose([a.sum(),b.sum()],[1,1])
    w=z if statistic!='meanlog' else np.log2(pseudo+z)
    up=(a*w).sum(axis=0);lo=(b*w).sum(axis=0)
    upper=fn(a*w)/fn(a);lower=fn(b*w)/fn(b)
    if statistic=='ratio':
        return np.log2(up/lo),np.log2(upper/lower)
    if statistic in ('difference','meanlog'):
        return up-lo,upper-lower
    raise ValueError(statistic)
