# investigations/state_mixture/code/recovery.py
"""Sensitivity of the sign argument to unknown element-specific assay recovery."""
from common import *
from effects import stat
from weighting import single_collection
from panels import read_panels,eligible
from opposite import groups
from itertools import product


def extremum(young,old,largest):
    """For positive weights in [1,F], optimum is a cutoff in young/old ratio.

    At an optimal ratio r, raising a weight helps iff young - r*old > 0.
    Zero in old and positive young goes to the end of the ordering.
    """
    assert old.sum()>0 and young.sum()>0 and min(old.min(),young.min())>=0
    ratio=np.full(len(old),np.inf)
    np.divide(young,old,where=old>0,out=ratio)
    ix=np.argsort(ratio,kind='stable')
    if largest:ix=ix[::-1]
    y=np.r_[0.,np.cumsum(young[ix])]
    o=np.r_[0.,np.cumsum(old[ix])]
    def evaluate(f):
        assert f>=1.
        values=(y[-1]+(f-1.)*y)/(o[-1]+(f-1.)*o)
        pick=np.argmax(values) if largest else np.argmin(values)
        return float(values[pick]),int(pick)
    return evaluate


def verify():
    y=np.array([.3,.2,1.,0.,0.,9.,.75,4.])
    o=np.array([0.,1.,.1,2.5,0.,.8,30.,1.])
    for f in [1.,1.1,4.,100.]:
        w=np.array(list(product([1.,f],repeat=len(o))))
        full=(w@y)/(w@o)
        for largest,goal in [(True,full.max()),(False,full.min())]:
            np.testing.assert_allclose(extremum(y,o,largest)(f)[0],goal,atol=1.e-11)
    print('All extrema verified against direct endpoint enumeration.')


def upper(a,b,f,q):
    ma,na=a(f)
    mb,nb=b(f)
    return np.log2((1-q+q*ma)/(1-q+q*mb)),na,nb


def needed(a,b,q,target):
    """Threshold on maximum/minimum recovery for specified fraction and log-ratio target."""
    lo,hi=1.,2.
    if upper(a,b,lo,q)[0]>=target:return 1.
    while hi<1.e5 and upper(a,b,hi,q)[0]<target:
        hi*=2.
    if upper(a,b,hi,q)[0]<target:return np.inf
    for _ in range(36):
        mid=(lo+hi)/2.
        if upper(a,b,mid,q)[0]>=target:hi=mid
        else:lo=mid
    assert upper(a,b,hi,q)[0]>=target
    return hi


def run():
    verify()
    x=positions()
    p=read_panels()
    _,anchor=eligible(x,'main')
    raw=bulk_counts()
    rel=raw/raw[anchor].mean(0)
    rows,empirical=[],[]
    actual=readtab(OUT/'opposite.tsv').query("mode=='main' and assay=='end' and not distal and not disjoint")
    for ref in ['F','M','both']:
        original=normal_counts(x,ref)[STATES].to_numpy()
        normalized=original/original[anchor].mean(0)
        pooled=original[anchor,9:].sum(0)
        nongc=normalized[:,9:]@(pooled/pooled.sum())
        for code in ['11','22']:
            target=groups(p,'main',code)
            i,j=target['LB'],target['GA']
            assert not len(np.intersect1d(i,j))
            y=np.log2(rel[i].mean(0)/rel[j].mean(0))
            observed=stat(y)
            np.testing.assert_allclose(actual[actual.split==int(code)].effect.item(),observed['effect'],atol=1.e-10)
            for donor in EARLIER:
                ix=STATES.index(donor)
                a=extremum(normalized[i,ix],normalized[i,0],True)
                b=extremum(normalized[j,ix],normalized[j,0],False)
                for q in [1.,.2,.1]:
                    row=dict(ref=ref,split=code,donor=donor,exchange=q,
                             observed=observed['effect'],lo=observed['lo'],
                             reverse=needed(a,b,q,0.),reach_low=needed(a,b,q,observed['lo']),
                             reach_point=needed(a,b,q,observed['effect']))
                    for scale in [1,2,4,8,16]:
                        val,na,nb=upper(a,b,scale,q)
                        row['effect'+str(scale)] = val
                        row['n_high_a'+str(scale)] = na
                        row['n_high_b'+str(scale)] = nb
                    rows.append(row)
            # This branch estimates *one* recovery per element using adult controls.
            # The opposite collection supplies the genotype contrast.
            for b0,train in enumerate(['March','July']):
                test='July' if b0==0 else 'March'
                obs=single_collection(y,test)
                controls=rel[:,(BATCH==b0)&(~BULK)].mean(1)
                for prior,share in product([.25,1.],[1.,.9,.7]):
                    template=normalized[:,0]*share+nongc*(1.-share)
                    h=(controls+prior)/(template+prior)
                    g=normalized[:,:9]*h[:,None]
                    g/=g[anchor].mean(0)
                    a=g[i].mean(0)
                    b=g[j].mean(0)
                    da,db=a/a[0],b/b[0]
                    effect=np.log2(da/db)
                    for k,donor in enumerate([GC,*EARLIER]):
                        empirical.append(dict(ref=ref,split=code,train=train,test=test,offset=prior,
                              adult_share=share,donor=donor,a_vs_adult=da[k],b_vs_adult=db[k],
                              predicted=effect[k],opposed=da[k]<1 and db[k]>1,
                              observed=obs['effect'],lo=obs['lo'],hi=obs['hi'],
                              h_a_p05=np.quantile(h[i],.05),h_a_p95=np.quantile(h[i],.95),
                              h_b_p05=np.quantile(h[j],.05),h_b_p95=np.quantile(h[j],.95)))
    t=pd.DataFrame(rows)
    v=pd.DataFrame(empirical)
    write(t,'recovery_extremes.tsv')
    write(v,'recovery_calibrated.tsv')
    print(t.query("split=='11'").groupby(['ref','exchange'])[
        ['reverse','reach_low','reach_point','effect1','effect2','effect4','effect8']
        ].agg(dict(reverse='min',reach_low='min',reach_point='min',effect1='max',effect2='max',
                      effect4='max',effect8='max')).round(4).to_string())
    z=v.query("donor!='P63mat'")
    print(z.groupby(['split','ref']).agg(n=('donor','size'),opposed=('opposed','sum'),
          max_effect=('predicted','max'),max_a=('a_vs_adult','max'),min_b=('b_vs_adult','min')).round(4).to_string())


if __name__=='__main__':
    run()
