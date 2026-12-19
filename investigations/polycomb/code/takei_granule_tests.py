# investigations/polycomb/code/takei_granule_tests.py
"""Check normal image associations using the two granule mRNA groups in each spatial sample."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from helpers import AUTO,TAB,hash_file,read,write
from side_evidence import chromosome_draws
from takei_granule_profiles import MAIN,path
from takei_predict import regional,sites,TARGETS_COMMON
from takei_equal_depth import predict_result

METRICS={'median':'','mean':'mean__','cell_mean':'equal_mean__'}


def collect(bins):
    groups={};rows=[]
    valid=np.ones(len(bins),dtype=bool)
    for rep in [1,2]:
        proof=read(TAB/f'takei_granule_rep{rep}_summary.tsv')
        assert hash_file(path(rep))==proof.sha.item() and proof.rep.item()==rep
        g=pd.read_parquet(path(rep),use_threads=False)
        assert not g.duplicated(['leiden','bin_id']).any()
        for index in [0,1]:
            v=g[g.leiden.eq(index)].set_index('bin_id').loc[bins]
            assert v.autosome.all() and v.complete.all() and v.rep.eq(rep).all()
            keep=(v.spots.ge(30)&v.cells.ge(10)).to_numpy()
            valid&=keep
            groups[rep,index]=v
            rows.append(dict(rep=rep,leiden=index,bins=len(v),usable=keep.sum(),min_spots=v.spots.min(),
                       med_spots=v.spots.median(),min_cells=v.cells.min(),med_cells=v.cells.median()))
    coverage=pd.DataFrame(rows).assign(shared_bins=valid.sum())
    print(coverage.to_string(index=False))
    write(coverage,TAB/'takei_granule_coverage.tsv')
    return {k:v[valid] for k,v in groups.items()},valid


def consistency(groups):
    rows=[]
    for summary,prefix in METRICS.items():
        for marker in MAIN:
            x={k:v[prefix+marker].to_numpy() for k,v in groups.items()}
            for rep,subset in groups:
                for name,indices in [('replicate',(3-rep,subset)),('same_tissue',(rep,1-subset)),
                                     ('cross',(3-rep,1-subset))]:
                    y=x[rep,subset];z=x[indices]
                    assert np.isfinite(y).all() and np.isfinite(z).all()
                    rows.append(dict(summary=summary,marker=marker,rep=rep,leiden=subset,
                         other_rep=indices[0],other_leiden=indices[1],pair=name,n=len(y),
                         spearman=spearmanr(y,z).statistic,pearson=np.corrcoef(y,z)[0,1]))
    df=pd.DataFrame(rows)
    print(df[(df.summary=='median')&(df.pair=='replicate')&(df.rep==1)].pivot(
        index='marker',columns='leiden',values='spearman').round(3).to_string())
    write(df,TAB/'takei_granule_agreement.tsv')


def k36(bins,x,groups):
    original=read(TAB/'timing_weights.tsv.gz')
    w=original[(original.population=='primary')&(original.rule=='base')].set_index('landmark')
    assert w.index.is_unique and len(w)==4752
    np.testing.assert_allclose(w[['upper','lower']].sum(),[1.,1.])
    chosen=x[x.bin_id.isin(bins)].reset_index(drop=True)
    a=w.loc[chosen.landmark,['upper','lower']].reset_index(drop=True)
    # Retain original site weights, combining sites within their shared 200 kb
    # region before contrasting imaging measures that would otherwise be repeated.
    weights=a.groupby(chosen.bin_id).sum().reindex(bins,fill_value=0.)
    h,l=weights.to_numpy().T
    upper,lower=h.sum(),l.sum()
    h=h/upper
    l=l/lower
    signals=next(iter(groups.values()))
    assert np.array_equal(bins,signals.index)
    draw=chromosome_draws(signals.chrom.to_numpy())
    mass=draw(np.column_stack([h,l]))
    samples=[];details=[];diff={}
    for summary,prefix in METRICS.items():
        fields=[prefix+k for k in MAIN]
        for key,p in groups.items():
            y=p[fields].to_numpy()
            z=(y-y.mean(axis=0))/y.std(axis=0)
            high=h@z;low=l@z
            bs=draw(h[:,None]*z)/mass[:,:1]-draw(l[:,None]*z)/mass[:,1:]
            assert np.isfinite(bs).all()
            diff[summary,*key]=high-low,bs
            for i,label in enumerate(MAIN):
                q=np.quantile(bs[:,i],[.025,.975])
                samples.append(dict(summary=summary,rep=key[0],leiden=key[1],marker=label,n_sites=len(chosen),
                          n_bins=chosen.bin_id.nunique(),positive_weight_bins=int((h+l>0).sum()),
                          retained_upper=upper,retained_lower=lower,upper=high[i],lower=low[i],
                          delta=high[i]-low[i],chr_low=q[0],chr_high=q[1]))
        for rep in [1,2]:
            a,b=diff[summary,rep,0]
            c,d=diff[summary,rep,1]
            ci=np.quantile(d-b,[.025,.975],axis=0)
            for i,label in enumerate(MAIN):
                details.append(dict(summary=summary,rep=rep,marker=label,cluster_1_minus_0=c[i]-a[i],
                                    chr_low=ci[0,i],chr_high=ci[1,i]))
    table=pd.DataFrame(samples)
    print('standardized image marker contrasts between K36 response groups')
    print(table[table.summary=='median'].pivot(index='marker',columns=['rep','leiden'],values='delta').round(4).to_string())
    write(table,TAB/'takei_granule_k36.tsv')
    write(pd.DataFrame(details),TAB/'takei_granule_k36_differences.tsv')
    write(pd.DataFrame(dict(bin_id=bins,upper=h,lower=l)),TAB/'takei_granule_weights.tsv.gz')


def predict(d,models,groups):
    report=[];fitted=[]
    chrom=d.chrom.to_numpy()
    y=d[TARGETS_COMMON].to_numpy(dtype='f8')
    centered=(y-y.mean(axis=0))**2
    sums=np.stack([centered[chrom==c].sum(axis=0) for c in AUTO])
    rng=np.random.default_rng(36714)
    draws=rng.multinomial(19,np.ones(19)/19,size=4000)
    for name,features in models.items():
        given=d[features].to_numpy(dtype='f8')
        reference=predict_result(given,y,chrom)
        for summary,prefix in METRICS.items():
            fields=[prefix+k for k in MAIN]
            for (rep,cluster),x in groups.items():
                assert np.array_equal(d.bin_id,x.index)
                observed=np.column_stack([given,x[fields].to_numpy()])
                extra=predict_result(observed,y,chrom)
                result=(reference-extra).sum(axis=0)/sums.sum(axis=0)
                ci=np.quantile((draws@(reference-extra))/(draws@sums),[.025,.975],axis=0)
                for i,target in enumerate(TARGETS_COMMON):
                    key=dict(summary=summary,adjust=name,rep=rep,leiden=cluster,target=target,n=len(d))
                    report.append(dict(**key,baseline=1-reference[:,i].sum()/sums[:,i].sum(),
                                delta=result[i],low=ci[0,i],high=ci[1,i]))
                    for j,c in enumerate(AUTO):
                        fitted.append(dict(**key,chrom=c,baseline_error=reference[j,i],image_error=extra[j,i],
                                           denominator=sums[j,i]))
    r=pd.DataFrame(report)
    print('added predictive value across chromosomes')
    print(r[(r.summary=='median')&r.target.isin(['me3_d','k36me2_d'])].pivot(
                index=['adjust','target'],columns=['rep','leiden'],values='delta').round(4).to_string())
    write(r,TAB/'takei_granule_prediction.tsv')
    write(pd.DataFrame(fitted),TAB/'takei_granule_errors.tsv.gz')


def main():
    d,controls=regional('median')
    x,_,_=sites('median')
    assert len(d)==10873 and len(x)==4541
    groups,valid=collect(d.bin_id)
    d=d.loc[valid].reset_index(drop=True)
    consistency(groups)
    k36(d.bin_id,x,groups)
    predict(d,controls,groups)


if __name__=='__main__':
    main()
