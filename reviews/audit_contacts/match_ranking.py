# reviews/audit_contacts/match_ranking.py
"""Within-stratum permutations keep the exact distribution of selected resolution fixed."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,hashlib

out=Path(sys.argv[1])
seed=8323
draws=10000
fields=['n_hit','mean_minus_log10_p','mean_abs_logFC']
print(sys.version,pd.__version__,np.__version__,'seed',seed,'draws',draws)
def candidates(age):
    path=out/(age+'_refits.tsv.gz')
    with path.open('rb') as fh:print(path,hashlib.file_digest(fh,'sha256').hexdigest())
    f=pd.read_table(path)
    a=f[f.rule.eq('all')].copy()
    g=a.groupby('cluster')
    valid=g.size().eq(g.n.first())&g.size().gt(1)&g.size().eq(g.resolution.nunique())
    x=a[a.cluster.isin(valid[valid].index)].copy()
    assert x.historical.dtype==bool
    assert x.groupby('cluster').historical.sum().eq(1).all()
    assert x.groupby('cluster').chr1.nunique().eq(1).all()
    assert x.groupby('cluster').finest.sum().eq(1).all()
    assert (x.PValue>0).all()
    x['n_hit']=x.FDR.lt(.05).astype(int)
    x['mean_minus_log10_p']=-np.log10(x.PValue)
    x['mean_abs_logFC']=x.logFC.abs()
    x['span']=x.start2-x.start1
    finest=x[x.finest].set_index('cluster').span
    x['span_bin']=np.floor(np.log2(x.cluster.map(finest)/50000)).astype(int)
    x['shape']=x.cluster.map(x.sort_values('resolution').groupby('cluster').resolution.agg(
        lambda a:','.join(str(v//1000) for v in a)))
    ref=pd.read_table(out/(age+'_ranking.tsv'))
    before=ref.groupby(['shape','resolution','historical'])[['n','q_hits']].sum()
    after=x.groupby(['shape','resolution','historical']).agg(n=('cluster','size'),q_hits=('n_hit','sum'))
    pd.testing.assert_frame_equal(before,after)
    use=x.cluster.isin(f.loc[f.rule=="historical","cluster"])
    print(age,"complete clusters absent from current lab table",x.loc[~use,"cluster"].nunique(),x.loc[~use,"cluster"].unique())
    x=x[use].copy()
    print(age,'eligible',x.cluster.nunique(),'all multi',int(f.loc[f.rule=='historical','n'].gt(1).sum()))
    return x

def evaluate(x,age,match,child):
    rng=np.random.default_rng(child)
    if match=='shape': keys=['shape']
    if match=='chrom': keys=['shape','chr1']
    if match=='span': keys=['shape','chr1','span_bin']
    sims=np.zeros((draws,len(fields)))
    expect=np.zeros(len(fields))
    group_rows=[]
    varied=0
    for _,d in x.groupby(keys,sort=True):
        d=d.sort_values(['cluster','resolution'])
        n=d.cluster.nunique()
        width=d.resolution.nunique()
        assert n*width==len(d)
        choices=d.historical.to_numpy().reshape(n,width).argmax(axis=1)
        frequencies=np.bincount(choices,minlength=width)
        values=d[fields].to_numpy().reshape(n,width,len(fields))
        observed=values[np.arange(n),choices].sum(axis=0)
        mean=(values.sum(axis=0)*frequencies[:,None]).sum(axis=0)/n
        expect+=mean
        can_vary=(frequencies>0).sum()>1
        if can_vary:
            varied+=n
            # Every row is a new random reassignment of previous winning resolutions.
            which=rng.permuted(np.broadcast_to(choices,(draws,n)),axis=1)
            assert np.array_equal(np.sort(which[:20],axis=1),np.broadcast_to(np.sort(choices),(20,n)))
            for j,k in enumerate(fields):
                sims[:,j]+=values[np.arange(n),which,j].sum(axis=1)
        else:
            sims+=observed
        group_rows.append(dict(age=age,match=match,**{k:d[k].iloc[0] for k in keys},n=n,
              varied=can_vary,winners=','.join(map(str,frequencies)),hits=int(observed[0]),expected=mean[0]))
    observed=x.loc[x.historical,fields].sum().to_numpy()
    n=x.cluster.nunique()
    assert sum(r['n'] for r in group_rows)==n and sum(r['hits'] for r in group_rows)==observed[0]
    scales=np.array([1,n,n])
    observed/=scales
    sims/=scales
    expect/=scales
    err=np.abs(sims.mean(axis=0)-expect)
    assert np.all(err<=6*sims.std(axis=0)/np.sqrt(draws)+1e-9)
    result=[]
    for j,k in enumerate(fields):
        lo,hi=np.quantile(sims[:,j],[.025,.975])
        result.append(dict(age=age,match=match,measure=k,n=n,n_varied=varied,strata=len(group_rows),
             actual=observed[j],expected=expect[j],excess=observed[j]-expect[j],lo=lo,hi=hi,
             n_at_least=sum(sims[:,j]>=observed[j]-1.e-10),draws=draws))
    return result,group_rows,pd.DataFrame(sims,columns=fields).assign(age=age,match=match)

rows=[]; groups=[]; samples=[]
children=iter(np.random.SeedSequence(seed).spawn(6))
for age in ['adult','P13']:
    x=candidates(age)
    for match in ['shape','chrom','span']:
        result,parts,values=evaluate(x,age,match,next(children))
        rows.extend(result);groups.extend(parts);samples.append(values)
        print(age,match,result[0])
d=pd.DataFrame(rows)
d.to_csv(out/'ranking_diagnostic.tsv',sep='\t',index=False)
pd.DataFrame(groups).to_csv(out/'ranking_strata.tsv',sep='\t',index=False)
pd.concat(samples).to_csv(out/'ranking_draws.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
print(d.round(5).to_string(index=False))
print('PASS')
