# investigations/polycomb/code/within_labels.py
"""Alternative K36me2 assignments and site-specific genotype label controls within the same genes."""
from itertools import permutations,product

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from label_controls import alternatives
from me1_within import inputs,delta,assess
from side_evidence import chromosome_draws
from within_influence import assignments
from within_orientation import features,balanced


def choice(d,score,baseline):
    adequate=d.groupby("id").internal.transform("sum").ge(2)
    eligible=d.expressed&d.internal&adequate
    z=pd.Series(score[eligible].round(10),index=d.index[eligible])
    v=z.groupby(d.id[eligible],sort=False)
    high=v.idxmax().to_numpy();low=v.idxmin().to_numpy()
    assert np.all(score[high]>score[low]) and len(high)==1451
    assert d.id.iloc[high].is_unique
    np.testing.assert_array_equal(d.id.to_numpy()[high],d.id.to_numpy()[low])
    u=features(d,baseline,'sequence','none',[],'initial')
    w,info=balanced(d,high,low,u)
    info.update(training=w[:,0]@score-w[:,1]@score)
    return w,info


def sex_checks(d,logs):
    x=logs['k36'].reshape(len(d),2,6)
    y=x[:,1]-x[:,0]
    both=logs['k36'].mean(axis=1)
    assert np.isfinite(both).all()
    for i,(a,b) in enumerate(product(permutations([0,1,2]),permutations([4,5]))):
        idx=[a[0],b[0]]
        other=[a[1],b[1]]
        yield 'drop4',i,y[:,idx].mean(axis=1),x[:,0,a[2]],y[:,other].mean(axis=1)
    for label,idx,other in [('male',[0,1,2],[3,4,5]),('female',[3,4,5],[0,1,2]),
                            ('male_to_female_drop4',[0,1,2],[4,5]),('female_drop4_to_male',[4,5],[0,1,2])]:
        # The pooled initial level is invariant to genotype labeling. In the
        # restricted comparisons the fourth pair also leaves the pooled mean.
        control=both if 'drop4' not in label else x[:,:,[0,1,2,4,5]].mean(axis=(1,2))
        yield label,0,y[:,idx].mean(axis=1),control,y[:,other].mean(axis=1)


def measures(raw,w):
    for age in ['early','adult']:
        v=raw[age]
        a=w[:,0]@v;b=w[:,1]@v
        logdiff=(w[:,0]-w[:,1])@np.log2(v+.025)
        yield age,'ratio',np.log2(a/b)
        yield age,'meanlog',logdiff


def y_permutation(raw,w,metadata):
    rows=[]
    for stage,measure,v in measures(raw,w):
        labels,t=alternatives(metadata[stage],['collection','sex'])
        assert len(labels)==24
        effect=t@v
        np.testing.assert_allclose(effect[labels.original],delta(v),atol=1.e-8)
        rows.append(labels.assign(stage=stage,measure=measure,effect=effect))
    return pd.concat(rows,ignore_index=True)


def x_permutation(d,logs,raw,metadata):
    labels,mat=alternatives(metadata['k36'],['sex','birth_YYMMDD'])
    assert len(labels)==240
    x=logs['k36']
    inv=x.mean(axis=1)
    records=[]
    for j,v in enumerate(mat):
        target=x@v
        w,info=choice(d,target,inv)
        if labels.at[j,'original']:
            np.testing.assert_allclose(target,d.k36_effect,atol=1.e-8)
        vals={}
        for stage,metric,t in measures(raw,w):
            vals[stage+'_'+metric]=delta(t)
        for metric in ['ratio','meanlog']:
            vals['interaction_'+metric]=vals['adult_'+metric]-vals['early_'+metric]
        records.append({**info,**vals,**labels.iloc[j].to_dict()})
        if j%40==0:
            print('K36 labelings fitted',j+1,flush=True)
    out=pd.DataFrame(records)
    for key in vals:
        np.testing.assert_allclose(out[key],-out[key].to_numpy()[::-1],atol=2.e-8)
    return out


def summarize(x,y):
    rows=[]
    def row(assay,measure,selected,v):
        a0=v[selected].item()
        return dict(assay=assay,measure=measure,actual=a0,n=len(v),lower_or_equal=(v<=a0+1.e-9).sum(),
                   upper_or_equal=(v>=a0-1.e-9).sum(),abs_at_least=(abs(v)>=abs(a0)-1.e-9).sum(),
                   minimum=v.min(),maximum=v.max())
    for field in x:
        if field.endswith(('_ratio','_meanlog')):
            rows.append(row('K36',field,x.original,x[field]))
    for (stage,metric),z in y.groupby(['stage','measure']):
        rows.append(row('K27me3',stage+'_'+metric,z.original,z.effect))
    return pd.DataFrame(rows)


def run():
    d,raw,metadata,logs,_=inputs('map30','initial')
    d["first"]=d.ordinal.eq(1)
    d["last"]=d.ordinal.eq(d.n_full)
    main=assignments(d)
    w={};records=[]
    for label,number,score,initial,test in sex_checks(d,logs):
        a,fit=choice(d,score,initial)
        held=(a[:,0]-a[:,1])@test
        records.append(dict(type=label,split=number,validation=held,**fit))
        w.setdefault(label,[]).append(a)
    y=y_permutation(raw,main,metadata)
    x=x_permutation(d,logs,raw,metadata)
    rank=summarize(x,y)
    cases=[];libraries=[];weight_table=[]
    fn=chromosome_draws(d.chrom.to_numpy())
    for label,a in w.items():
        avg=np.mean(a,axis=0)
        np.testing.assert_allclose(avg.sum(axis=0),1.,atol=1.e-9)
        key=dict(nomination=label,baseline='none')
        data={k:v for k,v in raw.items() if k!='k36'}
        assess(d,data,metadata,fn,key,avg,cases,libraries)
        ix=avg.sum(axis=1)>0
        weight_table.append(pd.DataFrame(dict(id=d.id.to_numpy()[ix],block=d.block.to_numpy()[ix],
                    high=avg[ix,0],low=avg[ix,1],nomination=label)))
    results=pd.DataFrame(cases)
    checks=pd.DataFrame(records)
    for name,panel in [('effects',results),('libraries',pd.concat(libraries,ignore_index=True)),('support',checks),
              ('k36',x),('me3',y),('ranks',rank),('weights',pd.concat(weight_table,ignore_index=True))]:
        write(panel,TAB/('within_labels_'+name+('.tsv.gz' if name in ['weights','libraries'] else '.tsv')))
    print(rank.round(5).to_string(index=False))
    print(checks.groupby('type')[['training','validation','ess','smd']].mean().round(5).to_string())
    print(results.query("measure=='ratio' and readout in ['adult','early','adult_minus_early']")[
        ['nomination','readout','estimate','low','high','chr_low','chr_high']].round(5).to_string(index=False))


if __name__=='__main__':
    run()

