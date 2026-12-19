# investigations/polycomb/code/flat_outcomes.py
"""Read fixed four-arm H3K27me3 effects, preserving the paired libraries within each fold."""
import argparse
import numpy as np
import pandas as pd

from age_interaction import estimate
from cross_outcomes import data,summarize,ORDER
from helpers import TAB,read,write


def sources(x,use_counts):
    yield from data('acetyl',x)
    if not use_counts:
        return
    labels=[];samples=[];tables=[];norms=[]
    for age in ['early','adult']:
        q=read(TAB/f'flat_{age}_sources.tsv').sort_values(['condition','rep']).reset_index(drop=True)
        assert q.condition.tolist()==['ctrl']*4+['mut']*4 and q.rep.tolist()==[1,2,3,4]*2
        tables.append(read(TAB/f'flat_{age}_counts.tsv.gz'))
        norms.append(read(TAB/f'raw_{age}_normalization.tsv'))
        samples.append(q)
        labels.extend(q.key.tolist())
    assert len(labels)==len(set(labels))==16
    for mode,width in [('map30','local'),('unique','local'),('mono','local'),('all','local'),('map30','near')]:
        count=[];calibrated=[]
        for q,t,n in zip(samples,tables,norms,strict=True):
            s=t[t['mode'].eq(mode)&t.scope.eq(width)].set_index('landmark')
            assert s.index.is_unique and len(s)==len(x)
            y=s.loc[x.landmark,q.key].to_numpy(dtype='f8')
            depth=q[mode].to_numpy()
            assert np.min(y)>=0 and np.min(depth)>0
            count.append(1.e6*y/depth)
            if width=='local' and mode in ['map30','unique']:
                z=n[n['mode'].eq(mode)].set_index('key').loc[q.key]
                np.testing.assert_array_equal(depth,z.depth)
                calibrated.append(y/z.median_ref.to_numpy())
        a=np.column_stack(count)
        v=dict(ratio=a,meanlog=np.log2(a+.25))
        if calibrated:
            v['relative_level']=np.column_stack(calibrated)
        yield mode+('_near' if width=='near' else ''),labels,v


def load(prefix):
    if prefix=='split':
        seq=list(map(str,range(8)))
    else:
        seq=['all']
    def get(name):
        return pd.concat([read(TAB/f'flat_{s}_{name}') for s in seq],ignore_index=True)
    return get('weights.tsv.gz'),get('validation.tsv'),get('means.tsv.gz'),get('support.tsv')


def probe_library(rule,df):
    # Each held pair appears in four folds with correlated assignments. Collapse
    # those repeated uses. Do not use six nominal libraries as independent tests
    # of a selection model trained on complementary halves.
    z=df[df.method.eq(rule)]
    assert not z.duplicated(['held_pair','fold','group']).any()
    if rule!='split':
        assert (z.groupby(['held_pair','group']).size()==4).all()
    y=z.groupby(['held_pair','group']).agg(n=('fold','size'),meanlog=('mean_log_difference','mean'),
                 logmean=('log_mean_ratio','mean'),control=('control','mean'),mutant=('mutant','mean')).reset_index()
    return y.assign(method=rule)


def analysis(wide,assays,x,rule,probes,weight_table,results,libs,per_fold):
    n=1 if rule!='split' else 36
    weights=[]
    for fold,b in wide.groupby('fold'):
        assert b.landmark.is_unique and b.landmark.isin(x.landmark).all()
        assert b.fold_n.eq(n).all() and b.supported.nunique()==1 and b.supported.iat[0]<=n
        v=b.set_index('landmark').reindex(x.landmark)[ORDER].fillna(0).to_numpy()
        np.testing.assert_allclose(v.sum(axis=0),1.,atol=1.e-8)
        selected=b.change.to_numpy()
        flat=b[ORDER[:2]].sum(axis=1).gt(0).to_numpy()
        tol=.025 if rule=='narrow' else .05
        assert (np.abs(selected[flat])<=tol+1.e-10).all() and (selected[~flat]>=.2-1.e-10).all()
        np.testing.assert_allclose(b[ORDER].to_numpy().T@b.held_change,
                 probes[probes.fold.eq(fold)&probes.variable.eq('checked')][ORDER].mean(),atol=1.e-7)
        weights.append(v)
        for mode,names,outcomes in assays:
            if mode not in ['plot','map30']:
                continue
            table=v.T@outcomes['ratio']
            assert (table>0).all()
            m=np.log2(table)
            lo=m[1]-m[0]
            hi=m[3]-m[2]
            for group,q in [('lower_ub',lo),('higher_ub',hi),('interaction',hi-lo)]:
                per_fold.append(dict(method=rule,fold=fold,mode=mode,group=group,usable=b.supported.iat[0],
                                     **estimate([q[:8],q[8:]])))
    assert len(weights)==8
    avg=np.mean(weights,axis=0)
    np.testing.assert_allclose(avg.sum(axis=0),np.ones(4),atol=1.e-9)
    # A locus may qualify in different arms across partitions. These are
    # averaged assignments and each age-specific library is measured once.
    merged=pd.DataFrame(avg,columns=ORDER).assign(method=rule,landmark=x.landmark)
    weight_table.append(merged[merged[ORDER].sum(axis=1).gt(0)])
    for mode,names,outcomes in assays:
        for scale,signal in outcomes.items():
            spec=dict(method=rule,mode=mode,scale=scale,n_sites=len(x),folds=len(weights),
                 n_used=(avg.sum(axis=1)>0).sum(),ngenome=x.chrom.nunique(),overlap=((avg>0).sum(axis=1)>1).sum())
            summarize(signal,avg,names,x,spec,results,libs)


def main(prefix,use_counts):
    x=read(TAB/'flat_positions.tsv.gz')
    a,v,m,s=load(prefix)
    assays=list(sources(x,use_counts))
    print('evidence',prefix,'landmarks',len(x),'sources',[item[0] for item in assays])
    results=[];libs=[];weights=[];folds=[];validation=[];exposures=[]
    for name,df in a.groupby('method'):
        b=m[m.method.eq(name)]
        q=s[s.method.eq(name)]
        assert sorted(q.fold.unique())==list(range(8))
        probe=b.groupby(['fold','variable'])[ORDER].mean().groupby('variable').mean()
        print(name,'support',len(q),'minimum ess',q.minimum_ess.min(),'gap',q.max_smd.max(),flush=True)
        print(probe.loc[probe.index.isin(['checked','ub_d','score','validation','hidden'])].round(4).to_string())
        exposures.append(probe.reset_index().assign(method=name))
        validation.append(probe_library(name,v))
        analysis(df,assays,x,name,b,weights,results,libs,folds)
    q=pd.DataFrame(results)
    print(q[q.scale.eq('ratio')].pivot(index=['method','mode'],columns='contrast',values='adult').round(3).to_string())
    key='flat_'+prefix+('_counts_' if use_counts else '_plot_')
    write(q,TAB/(key+'effects.tsv'))
    write(pd.DataFrame(libs),TAB/(key+'samples.tsv.gz'))
    write(pd.DataFrame(folds),TAB/(key+'folds.tsv'))
    write(pd.concat(weights,ignore_index=True),TAB/(key+'weights.tsv.gz'))
    write(pd.concat(validation,ignore_index=True),TAB/(key+'held.tsv'))
    write(pd.concat(exposures,ignore_index=True),TAB/(key+'exposure.tsv'))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('prefix',choices=['all','split'])
    a.add_argument('--counts',action='store_true')
    args=a.parse_args()
    main(args.prefix,args.counts)
