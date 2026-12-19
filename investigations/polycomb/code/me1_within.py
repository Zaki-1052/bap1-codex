# investigations/polycomb/code/me1_within.py
"""Test relative histone changes at two distinct 25 kb blocks within long coding genes."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import t

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from helpers import AUTO,TAB,read,write
from me1_blocks import K36_ALL,MODES,WIDTH
from side_evidence import chromosome_draws,population_contrast,welch4

HALVES={'A':[0,1,4,5],'B':[2,3,6,7]}
OPPOSITE={'A':'B','B':'A'}


def inputs(mode,stage):
    assert mode in MODES and stage in {'initial','ub','normal','all'}
    d=read(TAB/'me1_blocks_positions.tsv.gz')
    assert d.block.is_unique and d.eligible.all() and d.bp.between(WIDTH*.80,WIDTH).all()
    assert d.id.nunique()==2260 and set(d.chrom)==set(AUTO)
    assert np.all(np.diff(d.block)>0)
    arms=['me1','early','adult','ac']
    if stage in ['ub','all']:
        arms.append('ub')
    if stage in ['normal','all']:
        arms.append('normal')
    matrices={};meta={};logs={}
    stats=[]
    for key in arms:
        s=read(TAB/f'coding_{key}_libraries.tsv')
        source=read(TAB/f'me1_blocks_{key}_validation.tsv')
        assert s.key.equals(source.key) and s.sha256.equals(source.hash) and s[mode].equals(source[mode])
        q=read(TAB/f'me1_blocks_{key}_counts.tsv.gz')
        x=q[q['mode'].eq(mode)].reset_index(drop=True)
        assert x[['id','bp','block']].equals(d[['id','bp','block']])
        assert len(s)%2==0 and np.all(s['rep'].to_numpy()==[i+1 for i in range(len(s)//2)]*2)
        if key=='normal':
            assert s.condition.to_list()==['P12','P12','P94','P94']
        else:
            assert s.condition.to_list()==['ctrl']*(len(s)//2)+['mut']*(len(s)//2)
        y=x[s.key].to_numpy(dtype='f8')
        z=y*1.e9/s[mode].to_numpy()[None,:]/d.bp.to_numpy()[:,None]
        matrices[key]=z
        # The log of a rate with a half-read offset. In a genotype difference
        # the width cancels. Keep the original count to reproduce the transform.
        logs[key]=np.log2((y+.5)*1.e9/s[mode].to_numpy()[None,:]/d.bp.to_numpy()[:,None])
        meta[key]=s
        for i,v in s.iterrows():
            for area,keep in [('all',d.expressed),('interior',d.expressed&d.internal)]:
                n=y[keep.to_numpy(),i]
                stats.append(dict(mode=mode,key=v.key,assay=key,area=area,n=len(n),nzero=(n==0).sum(),
                               mean=n.mean(),median=np.median(n),p10=np.quantile(n,.10),p90=np.quantile(n,.90)))
    s=read(TAB/'k36_metadata.tsv').set_index('track').loc[K36_ALL].reset_index()
    assert s.condition.to_list()==['ctrl']*6+['mut']*6 and s.rep.to_list()==list(range(1,7))*2
    assert s.mark.eq('H3K36me2').all()
    s=s.assign(collection=s.birth_YYMMDD.astype(str),key=s.track)
    z=d[K36_ALL].to_numpy(dtype='f8')
    assert z.min()>=0
    matrices['k36']=z
    logs['k36']=np.log2(1.+z)
    meta['k36']=s
    np.testing.assert_allclose(delta(logs['k36']),d.k36me2_change,atol=1.e-7)
    for key in arms+['k36']:
        m=logs[key]
        d[key+'_effect']=delta(m)
        d[key+'_ctrl']=m[:,:m.shape[1]//2].mean(axis=1)
        if key in ['me1','early','adult']:
            for label,idx in HALVES.items():
                d[key+'_effect_'+label]=delta(m[:,idx])
                d[key+'_ctrl_'+label]=m[:,idx[:2]].mean(axis=1)
    assert meta['me1'].age.tolist()==['P63','P63','P78','P78']*2
    return d,matrices,meta,logs,stats


def delta(m):
    a,b=np.split(m,2,axis=-1)
    return (b-a).mean(axis=-1)


def design(meta):
    # Use only documented collection and sex strata, never inferred pair IDs.
    # For H3K36me2 the shared birth date is the stratum. The genotype effect
    # is estimable after all strata because the groups are exactly balanced.
    first=meta.condition.iat[0]
    group=meta.condition.ne(first).astype(float).to_numpy()
    x=pd.get_dummies(meta.collection,dtype=float).to_numpy()
    a=np.column_stack([x,meta.sex.eq(meta.sex.iat[0]).astype(float)])
    if np.linalg.matrix_rank(a)>np.linalg.matrix_rank(x):
        x=a
    x=np.column_stack([x,group])
    df=len(meta)-x.shape[1]
    assert np.linalg.matrix_rank(x)==x.shape[1] and df>0
    inv=np.linalg.inv(x.T@x)
    def estimate(values):
        b=inv@(x.T@values)
        residual=values-x@b
        v=inv[-1,-1]*(residual@residual)/df
        assert np.isfinite(v) and v>0
        beta=delta(values)
        np.testing.assert_allclose(b[-1],beta,atol=1.e-8)
        return dict(estimate=beta,variance=v,df=df)
    return estimate


def uncertainty(a):
    return t.ppf(.975,a['df'])*np.sqrt(a['variance'])


def effects(x,s,w,fn,scale,pseudo):
    h,l=w.T
    np.testing.assert_allclose(w.sum(axis=0),1.)
    v,boot=population_contrast(x,h,l,fn,statistic=scale,pseudo=pseudo)
    assert np.isfinite(boot).all() and np.isfinite(v).all()
    # Independent explicit direct calculation for every within-library contrast.
    if scale=='ratio':
        expected=np.log2((h@x)/(l@x))
    else:
        assert scale=='meanlog'
        expected=(h-l)@np.log2(pseudo+x)
    np.testing.assert_allclose(expected,v,atol=1.e-8)
    c,m=np.split(v,2)
    a=design(s)(v)
    half=uncertainty(a)
    wl,wh=welch4([c,m],[-1,1])
    genome=delta(boot)
    record=dict(**a,low=a['estimate']-half,high=a['estimate']+half,unpaired_low=wl,unpaired_high=wh,
           chr_low=np.quantile(genome,.025),chr_high=np.quantile(genome,.975),
           first=c.mean(),second=m.mean(),n_per_condition=len(c),
           cross_min=m.min()-c.max(),cross_max=m.max()-c.min())
    libraries=dict(key=s.key,condition=s.condition,collection=s.collection,sex=s.sex,
                   high_signal=h@x,low_signal=l@x,log_contrast=v)
    return record,genome,pd.DataFrame(libraries),[c,m]


def interaction(a,b):
    # Difference of estimates from non-overlapping P12 and adult samples.
    first,boot1,_,groups1=a
    second,boot2,_,groups2=b
    diff=second['estimate']-first['estimate']
    v1=first['variance'];v2=second['variance']
    df=(v1+v2)**2/(v1*v1/first['df']+v2*v2/second['df'])
    half=t.ppf(.975,df)*np.sqrt(v1+v2)
    wl,wh=welch4([*groups1,*groups2],[1,-1,-1,1])
    return dict(first=first['estimate'],second=second['estimate'],estimate=diff,
              low=diff-half,high=diff+half,df=df,variance=v1+v2,
              unpaired_low=wl,unpaired_high=wh,
              chr_low=np.quantile(boot2-boot1,.025),chr_high=np.quantile(boot2-boot1,.975))


def pairs(d,subset,which):
    keep=d.expressed.to_numpy().copy()
    if subset=='internal':
        keep &= d.internal.to_numpy()
    elif subset=='whole':
        keep &= d.bp.eq(WIDTH).to_numpy()
    else:
        assert subset=='all'
    g=d[keep]
    tie_high=tie_low=0
    if which=='ends':
        a=g[g.ordinal.eq(1)].set_index('id').block
        b=g[g.ordinal.eq(g.n_full)].set_index('id').block
        common=a.index.intersection(b.index)
        ix=pd.Index(d.block)
        h=ix.get_indexer(a.loc[common]);l=ix.get_indexer(b.loc[common])
        assert np.all(h>=0) and np.all(h<l)
    else:
        # Treat differences below numerical precision as ties. Resolve tied
        # extremes toward the TSS and record their frequency for both arms.
        v=g['me1_effect_'+which].round(10).groupby(g.id,sort=False)
        h=v.idxmax().to_numpy();l=v.idxmin().to_numpy()
        valid=h!=l
        extrema=g['me1_effect_'+which].round(10)
        def tie_count(side):
            tt=extrema.eq(v.transform(side)).groupby(g.id,sort=False).sum().to_numpy()
            return int((tt[valid]>1).sum())
        tie_high=tie_count('max');tie_low=tie_count('min')
        h=h[valid];l=l[valid]
        assert np.all(d['me1_effect_'+which].to_numpy()[h]>d['me1_effect_'+which].to_numpy()[l])
    assert np.all(d.id.to_numpy()[h]==d.id.to_numpy()[l])
    assert d.id.iloc[h].is_unique and np.all(h!=l)
    return h,l,tie_high,tie_low


def schemes(stage):
    yield 'equal',None
    yield 'oriented',None
    yield 'position',None
    for r in ['A','B']:
        yield 'baseline',r
        yield 'chromatin',r
        if stage in ['ub','all']:
            yield 'ubiquitin',r
        if stage in ['normal','all']:
            yield 'development',r


def balance(d,h,l,rule,baseline):
    first=np.minimum(h,l);last=np.maximum(h,l)
    orient=h<l
    features=[]
    if rule not in ['equal','oriented']:
        features=['midpoint','bp','GC','CG','hidden','unresolved','first','last']
    if baseline:
        features+=['adult_ctrl_'+baseline,'early_ctrl_'+baseline]
    if rule in ['chromatin','ubiquitin','development']:
        features+=['ac_ctrl','ac_effect','k36_ctrl','k36_effect']
    if rule=='ubiquitin':
        features+=['ub_ctrl','ub_effect']
    if rule=='development':
        features+=['normal_ctrl','normal_effect']
    u=d[features].astype(float).copy()
    for k in features:
        if k not in ['first','last','unresolved','bp']:
            u[k+'_sq']=u[k]**2
    a=u.to_numpy()[first]-u.to_numpy()[last]
    if rule=='equal':
        weights=np.full(len(h),1./len(h))
        error=0.
    else:
        if min(orient.sum(),(~orient).sum())<40:
            raise BalanceFailure('fewer than 40 in one orientation')
        with warnings.catch_warnings():
            warnings.simplefilter('error',PerfectSeparationWarning)
            p,q,audit=weigh(orient,pd.DataFrame(a,columns=u.columns))
        weights=(p+q)*.5
        error=audit.weighted_smd.abs().max() if len(audit) else 0.
        np.testing.assert_allclose(weights@orient.astype(float),.5,atol=1.e-7)
        if len(features):
            check=weights@(u.to_numpy()[h]-u.to_numpy()[l])
            relative=check/(np.std(a,axis=0)+1.e-8)
            assert np.abs(relative).max()<1.e-5
    if 1./(weights@weights)<100:
        raise BalanceFailure('effective number of genes below 100')
    w=np.zeros((len(d),2))
    w[h,0]=weights;w[l,1]=weights
    # The effective mass on every gene is the same in both arms.
    np.testing.assert_allclose(w.sum(axis=0),[1.,1.])
    assert np.all(w[h,0]==w[l,1]) and not np.any(w[:,0]*w[:,1])
    return w,error


def assess(d,matrices,meta,fn,key,w,results,libs):
    which=key['nomination']
    baseline=key['baseline']
    for scale in ['ratio','meanlog']:
        response={}
        for k,y in matrices.items():
            if which=='mean' and k=='me1':
                continue
            cols=list(range(y.shape[1]))
            if k=='me1' and which in HALVES:
                cols=HALVES[OPPOSITE[which]]
            if k in ['early','adult'] and baseline in HALVES:
                cols=HALVES[OPPOSITE[baseline]]
            s=meta[k].iloc[cols].reset_index(drop=True)
            a=effects(y[:,cols],s,w,fn,scale,1. if k=='k36' else .025)
            results.append(dict(**key,measure=scale,readout=k,**a[0]))
            libs.append(a[2].assign(**key,measure=scale,readout=k))
            response[k]=a
        results.append(dict(**key,measure=scale,readout='adult_minus_early',
                   **interaction(response['early'],response['adult'])))


def summarize(d,nomination,w,h,l):
    weight=w[h,0]
    out=dict(n=len(h),n5=int((h<l).sum()),effective=1./(weight@weight),
             max_weight=weight.max(),nearer_mass=weight@(h<l),median_distance=np.median(abs(d.ordinal.to_numpy()[h]-d.ordinal.to_numpy()[l]))*WIDTH)
    for f in ['midpoint','GC','CG','hidden','first','last','k36_effect','adult_effect','early_effect',
              'me1_effect_A','me1_effect_B','ac_effect','ub_effect','normal_effect']:
        if f not in d:
            continue
        x=d[f].to_numpy(dtype='f8')
        v=x[h]-x[l]
        out[f]=weight@v
        out[f+'_positive']=int((v>0).sum())
        out[f+'_negative']=int((v<0).sum())
        out[f+'_zero']=int((v==0).sum())
    if nomination in HALVES:
        out['assignment']=out['me1_effect_'+nomination]
        out['validation']=out['me1_effect_'+OPPOSITE[nomination]]
    return out


def run(stage):
    results=[];records=[];libs=[];weights=[];failed=[];stats=[]
    for mode in MODES:
        d,matrices,meta,logs,qc=inputs(mode,stage)
        d['first']=d.ordinal.eq(1)
        d['last']=d.ordinal.eq(d.n_full)
        stats.extend(qc)
        if mode=='map30':
            write(d,TAB/f'me1_within_{stage}_data.tsv.gz')
        fn=chromosome_draws(d.chrom.to_numpy())
        for subset in ['all','internal','whole']:
            if mode=='unique' and subset=='whole':
                continue
            scenarios={}
            choices=['A','B']+(['ends'] if subset=='all' else [])
            for which in choices:
                h,l,tie_high,tie_low=pairs(d,subset,which)
                trials=list(schemes(stage)) if which!='ends' and subset!='whole' else [('equal',None)]
                if mode=='unique':
                    trials=trials[:3]
                for rule,baseline in trials:
                    key=dict(mode=mode,area=subset,nomination=which,match=rule,baseline=baseline or 'none')
                    try:
                        w,error=balance(d,h,l,rule,baseline)
                    except (BalanceFailure,PerfectSeparationWarning) as exc:
                        failed.append(dict(**key,error=str(exc)))
                        continue
                    records.append(dict(**key,**summarize(d,which,w,h,l),max_smd=error,tie_high=tie_high,tie_low=tie_low))
                    weights.append(pd.DataFrame(dict(id=d.id.to_numpy()[h],high=d.block.to_numpy()[h],
                                       low=d.block.to_numpy()[l],weight=w[h,0])).assign(**key))
                    assess(d,matrices,meta,fn,key,w,results,libs)
                    if which in HALVES:
                        scenarios.setdefault((rule,baseline),[]).append(w)
            for (rule,baseline),selected in scenarios.items():
                if len(selected)==2:
                    key=dict(mode=mode,area=subset,nomination='mean',match=rule,baseline=baseline or 'none')
                    assess(d,matrices,meta,fn,key,np.mean(selected,axis=0),results,libs)
            print('done',mode,subset,len(results),'effects',len(failed),'unsupported',flush=True)
    out=pd.DataFrame(results)
    for name,table in [('support',pd.DataFrame(records)),('weights',pd.concat(weights,ignore_index=True)),
        ('effects',out),('samples',pd.concat(libs,ignore_index=True)),('depth',pd.DataFrame(stats)),
        ('unsupported',pd.DataFrame(failed,columns=['mode','area','nomination','match','baseline','error']))]:
        write(table,TAB/('me1_within_'+stage+'_'+name+('.tsv.gz' if name in ['weights','samples'] else '.tsv')))
    print(out.query("mode=='map30' and nomination=='mean' and measure=='ratio' and readout in ['adult','adult_minus_early']")[
            ['area','match','baseline','readout','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','ub','normal','all'])
    run(p.parse_args().stage)

