# investigations/polycomb/code/me1_size.py
"""How much of the H3K27me1–H3K27me3 coupling reflects depth and assay repeatability?"""
from itertools import combinations
import warnings

import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr

from helpers import AUTO,TAB,read,write
from branches import weigh,BalanceFailure,PerfectSeparationWarning
from coding_contrasts import fixed_data

SEED=672489
REPEAT=150
DRAW=np.random.default_rng(SEED).multinomial(19,np.ones(19)/19,size=4000)
COL=['me1_delta_A','me1_delta_B','adult_delta_A','adult_delta_B']


def inputs():
    d=read(TAB/'coding_methyl_forms.tsv.gz')
    assert d.id.is_unique and d.eligible.all() and len(d)==17936
    d['long']=d.gene_bp>=100000
    d['co_measured']=d.me1.notna()&d.adult.notna()
    assert len(d[d.expressed&d.long])==1471 and len(d[d.expressed&~d.long&d.co_measured])==5999
    observations={}
    for assay in ['me1','adult']:
        counts,s=fixed_data(assay)
        x=counts[(counts.scope=='coding')&counts['mode'].eq('map30')].set_index('id').loc[d.id]
        np.testing.assert_array_equal(d.retained_bp,x.bp)
        assert s.condition.tolist()==['ctrl']*4+['mut']*4 and s.rep.tolist()==[1,2,3,4]*2
        y=x[s.key].to_numpy(dtype='i8')
        depth=s.map30.to_numpy(dtype='f8')
        observations[assay]=(y,depth)
        a,b=changes(y,depth)
        np.testing.assert_allclose(a,d[assay+'_delta_A'],atol=1.e-8)
        np.testing.assert_allclose(b,d[assay+'_delta_B'],atol=1.e-8)
        for ids,k in [([0,1],'A'),([2,3],'B')]:
            u=np.log2(.5+y[:,ids].mean(axis=1))
            d[assay+'_reads_'+k]=u
    return d,observations


def changes(y,n):
    z=np.log2((y+.5)*1.e6/n)
    return (z[:,4:6]-z[:,:2]).mean(axis=1),(z[:,6:8]-z[:,2:4]).mean(axis=1)


def block_covariance(d,values,weights):
    # Chromosomes are drawn in common across the two groups. Matrix positions
    # are always the same 19 autosomes, including empty draws and empty regions.
    codes=pd.Index(AUTO).get_indexer(d.chrom)
    assert np.min(codes)>=0
    y=np.asarray(values,dtype='f8')
    weights=np.asarray(weights,dtype='f8')
    assert np.isfinite(y).all() and np.all(weights>=0) and np.isclose(weights.sum(),1.)
    moments=np.column_stack([np.ones(len(y)),y])
    totals=np.stack([moments[codes==j].T@(moments[codes==j]*weights[codes==j,None]) for j in range(19)])
    stats=np.vstack([np.ones(19),DRAW])@totals.reshape(19,-1)
    m=stats.reshape(-1,moments.shape[1],moments.shape[1])
    assert np.min(m[:,0,0])>0
    m=m/m[:,0,0,None,None]
    return m[:,1:,1:]-m[:,1:,0,None]*m[:,0,None,1:]


def corr(cov,i,j):
    den=cov[:,i,i]*cov[:,j,j]
    assert np.min(den)>0
    return cov[:,i,j]/np.sqrt(den)


def coupled(d,v,w):
    # v contains the two collection-specific differences in each assay. A second
    # version of the pooled contrast is rank-based with the pooled ranks held fixed.
    x1,x2,y1,y2=v.T
    x=(x1+x2)/2
    y=(y1+y2)/2
    g=np.column_stack([v,x,y,rankdata(x),rankdata(y)])
    m=block_covariance(d,g,w)
    same=(m[:,0,2]+m[:,1,3])/2.
    separate=(m[:,0,3]+m[:,1,2])/2.
    denominator=m[:,0,1]*m[:,2,3]
    valid=(m[:,0,1]>0)&(m[:,2,3]>0)
    def adj(val):
        a=np.full(len(val),np.nan)
        a[valid]=val[valid]/np.sqrt(denominator[valid])
        return a
    return dict(pearson=corr(m,4,5),rank=corr(m,6,7),repeat_me1=corr(m,0,1),repeat_me3=corr(m,2,3),
         r_aa=corr(m,0,2),r_bb=corr(m,1,3),r_ab=corr(m,0,3),r_ba=corr(m,1,2),
         cross_cov=separate,same_cov=same,latent_cross=adj(separate),latent_all=adj((same+separate)/2),
         slope=m[:,4,5]/m[:,4,4],cov_me1=m[:,0,1],cov_me3=m[:,2,3],
         std_me1=np.sqrt(m[:,4,4]),std_me3=np.sqrt(m[:,5,5]))


def interval(stamp,metric,x):
    z=x[1:]
    success=np.isfinite(z)
    # A nonpositive split covariance supplies no reliability estimate. Avoid
    # interpreting finite tails from severely unstable denominator draws.
    a,b=np.quantile(z[success],[.025,.975]) if success.mean()>=.95 else (np.nan,np.nan)
    return dict(**stamp,metric=metric,estimate=x[0],low=a,high=b,draws=len(z),valid=success.sum(),
                outside=(((z>1)|(z< -1))&success).sum() if metric.startswith('latent') else 0)


def panels(d):
    expression=d.expressed
    measured=d.co_measured
    yield 'observed',measured
    yield 'expressed',measured&expression
    yield 'all_expressed',expression
    yield 'no_overlap',expression&measured&~d.overlapping_gene
    yield 'intact',expression&measured&d.intact
    yield 'read_50',expression&d.me1_mean_count.ge(50)&d.adult_mean_count.ge(50)
    yield 'read_100',expression&d.me1_mean_count.ge(100)&d.adult_mean_count.ge(100)
    for count in [1,25,100,500,1000]:
        yield f'baseMean_{count}',measured&d.paired_rna&d.baseMean.ge(count)
    for edge in [5.,20.]:
        # Control abundance from the transcript model is not used. Retain
        # loci by both technical count measures without the RNA criterion.
        yield f'count_only_{int(edge)}',d.me1_mean_count.ge(edge)&d.adult_mean_count.ge(edge)


def overview(d):
    records=[]
    for name,flag in panels(d):
        values={}
        sizes={}
        for category in ['long','short']:
            keep=d.long if category=='long' else ~d.long
            g=d[keep&flag].copy()
            if len(g)<30:
                raise ValueError((name,category,len(g)))
            stamp=dict(panel=name,size=category,n=len(g),n_long=int((flag&d.long).sum()),n_short=int((flag&~d.long).sum()),
                       median_1=g.me1_mean_count.median(),median_3=g.adult_mean_count.median())
            sizes[category]=stamp
            w=np.ones(len(g))/len(g)
            v=coupled(g,g[COL].to_numpy(),w)
            if g.co_measured.all():
                y=g[['me1','adult']].to_numpy()
                z=block_covariance(g,np.column_stack([y,rankdata(y,axis=0)]),w)
                v['fitted_pearson']=corr(z,0,1)
                v['fitted_rank']=corr(z,2,3)
                np.testing.assert_allclose(v['fitted_rank'][0],spearmanr(*y.T).statistic,atol=1.e-9)
            values[category]=v
            records.extend(interval(stamp,k,a) for k,a in v.items())
        stamp=dict(**sizes['long'])
        stamp.update(size='difference',n=int(flag.sum()),median_1=np.nan,median_3=np.nan)
        for k in values['long'].keys()&values['short'].keys():
            records.append(interval(stamp,k,values['long'][k]-values['short'][k]))
    q=pd.DataFrame(records)
    write(q,TAB/'me1_size_overview.tsv')
    print(q[q.panel.eq('expressed')].pivot(index='metric',columns='size',values='estimate').round(4).to_string(),flush=True)


def matching(d):
    rows=[];summary=[];fail=[];weights=[]
    for label,mask in [('expressed',d.expressed),('all',d.co_measured)]:
        g=d[mask].reset_index(drop=True)
        for match,held in [('A','B'),('B','A')]:
            controls=['me1_reads_'+match,'adult_reads_'+match]
            outcome=['me1_delta_'+held,'adult_delta_'+held]
            for method in ['raw','counts','extended']:
                x=g[controls].astype(float).copy()
                if method=='extended':
                    x['fraction']=g.fraction
                    x['overlap']=g.overlapping_gene.astype(float)
                    if label=='expressed':
                        x['rna']=np.log1p(g.baseMean)
                for col in list(x.columns):
                    x[col+'_sq']=x[col]**2
                x['joint']=x[controls[0]]*x[controls[1]]
                x=pd.concat([x,pd.get_dummies(g.chrom,drop_first=True,dtype=float)],axis=1)
                if method=='raw':
                    x=g[[]]
                key=dict(panel=label,assigned=match,readout=held,method=method,n=len(g),
                         long=g.long.sum(),short=(~g.long).sum())
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,a=weigh(g.long,x)
                except (BalanceFailure,PerfectSeparationWarning) as e:
                    fail.append(dict(**key,error=str(e)))
                    continue
                metrics={}
                z=g[outcome].to_numpy()
                y=np.column_stack([z,rankdata(z,axis=0)])
                cov={name:block_covariance(g,y,w) for name,w in [('long',h),('short',l)]}
                for name,term in cov.items():
                    metrics[name]=dict(pearson=corr(term,0,1),pooled_rank=corr(term,2,3),
                               slope=term[:,0,1]/term[:,0,0])
                auxiliary=dict(ess_long=1/(h@h),ess_short=1/(l@l),max_smd=a.weighted_smd.abs().max() if len(a) else 0.,
                    log2_reads_me1=(h-l)@g[controls[0]],log2_reads_me3=(h-l)@g[controls[1]],
                    log2_held_me1=(h-l)@g['me1_reads_'+held],log2_held_me3=(h-l)@g['adult_reads_'+held],
                    bp_long=h@g.retained_bp,bp_short=l@g.retained_bp)
                summary.append(dict(**key,**auxiliary))
                weights.append(pd.DataFrame(dict(id=g.id,long=h,short=l)).assign(
                        panel=label,assigned=match,readout=held,method=method))
                for k in metrics['long']:
                    first=metrics['long'][k];other=metrics['short'][k]
                    for cat,value in [('long',first),('short',other),('difference',first-other)]:
                        rows.append(interval(dict(**key,size=cat),k,value))
    unsupported=pd.DataFrame(fail)
    if unsupported.empty:
        unsupported=pd.DataFrame(columns=['panel','assigned','readout','method','n','long','short','error'])
    write(unsupported,TAB/'me1_size_matching_failed.tsv')
    write(pd.DataFrame(summary),TAB/'me1_size_support.tsv')
    write(pd.concat(weights,ignore_index=True),TAB/'me1_size_weights.tsv.gz')
    q=pd.DataFrame(rows)
    write(q,TAB/'me1_size_matches.tsv')
    print(q.query("panel=='expressed' and metric=='pearson'").pivot(index=['method','assigned'],
              columns='size',values='estimate').round(4).to_string(),flush=True)


def thinning(d,sources):
    # Common detection depth rule applies within a gene and across its libraries.
    # Random thinning samples all positions with equal probability. This is a
    # measurement-noise check, not a model for a contiguous part of a gene.
    rng=np.random.default_rng(SEED)
    chosen=d.expressed&d.long
    selected=d[chosen]
    keep=selected.retained_bp.to_numpy()
    assert keep.min()>=50000
    rows=[]
    for width in [5000,10000,25000,50000]:
        probability=width/keep
        target=d.expressed&d.retained_bp.between(.75*width,1.25*width)
        assert target.sum()>=100 and not d.loc[target,'long'].any() if width<50000 else target.sum()>=100
        # The largest comparator can include partially retained long genes. Exclude them.
        target&=~d.long
        for rep in range(-2,REPEAT):
            original=rep==-2
            cohorts=target if original else chosen
            values=[];means=[]
            for label in ['me1','adult']:
                table,dep=sources[label]
                y=table[cohorts]
                if rep>=0:
                    y=rng.binomial(y,probability[:,None])
                a,b=changes(y,dep)
                values.extend([a,b])
                means.append(np.median(y.mean(axis=1)))
            x1,x2,y1,y2=values
            x=(x1+x2)/2
            y=(y1+y2)/2
            rows.append(dict(bp=width,iteration=rep,kind='short' if original else 'long' if rep<0 else 'thinned',
                         n=len(x),me1_median=means[0],me3_median=means[1],repeat_me1=np.corrcoef(x1,x2)[0,1],
                         repeat_me3=np.corrcoef(y1,y2)[0,1],pearson=np.corrcoef(x,y)[0,1],
                         rank=spearmanr(x,y).statistic))
    t=pd.DataFrame(rows)
    write(t,TAB/'me1_size_thinning.tsv')
    print(t.groupby(['bp','kind'])[['n','me1_median','me3_median','repeat_me1','repeat_me3','pearson','rank']].mean().round(4).to_string())


if __name__=='__main__':
    frame,reads=inputs()
    overview(frame)
    matching(frame)
    thinning(frame,reads)
