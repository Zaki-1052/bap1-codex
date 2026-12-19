# investigations/polycomb/code/position_components.py
"""Which term changes when H3K36me2 is ranked before intragenic selection?"""
import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from k36_six import pairs
from me1_within import inputs,interaction
from position_scales import positive_subset,scaled
from side_evidence import chromosome_draws
from within_mask import summarize

METHODS=['usual','pure_log','rank']


def choices(d,raw):
    pool=positive_subset(d,raw).to_numpy()
    v=raw['k36'][pool]
    scores={label:scaled(v,label) for label in METHODS}
    indices=pd.Index(d.block)
    positive_blocks=indices[pool]
    observed=read(TAB/'position_scales_pairs.tsv.gz')
    all_methods={}
    validations=[]
    order=None
    for label in METHODS:
        t=observed[observed.method==label].sort_values(['split','id']).reset_index(drop=True)
        assert len(t)==36*1449 and not t.duplicated(['split','id']).any()
        if order is None:
            order=t[['split','id']]
        else:
            assert order.equals(t[['split','id']])
        i=indices.get_indexer(t.high)
        j=indices.get_indexer(t.low)
        high=positive_blocks.get_indexer(t.high)
        low=positive_blocks.get_indexer(t.low)
        assert min(i.min(),j.min(),high.min(),low.min())>=0
        assert np.all(d.id.to_numpy()[i]==t.id) and np.all(d.id.to_numpy()[j]==t.id)
        h=d.chrom.to_numpy()[i]
        w=t.weight.to_numpy()/36.
        np.testing.assert_allclose(w.sum(),1.)
        for scale,values in scores.items():
            marker=values[:,6:]-values[:,:6]
            for rotation,(pick,base,verify) in enumerate(pairs('balanced')):
                use=t.split.eq(rotation).to_numpy()
                upper=high[use];lower=low[use]
                def effects(panel,take):
                    left=panel[upper][:,take].mean(axis=1)
                    right=panel[lower][:,take].mean(axis=1)
                    return left-right
                check=effects(marker,verify)
                chosen=effects(marker,pick)
                control=effects(values[:,:6],base)
                wt=w[use]*36.
                if scale==label:
                    np.testing.assert_allclose(check,t.held_gap.to_numpy()[use],atol=1.e-9)
                    assert np.min(chosen)>0
                    np.testing.assert_allclose(wt@control,0.,atol=1.e-7)
                validations.append(dict(method=label,scale=scale,split=rotation,selected=wt@chosen,
                      control=wt@control,verified=wt@check,n_positive=int((check.round(10)>0).sum()),
                      n_opposite=int((check.round(10)<0).sum()),n=len(wt),
                      weighted_positive=wt@(check.round(10)>0),weighted_opposite=wt@(check.round(10)<0)))
        all_methods[label]=(i,j,w,h)
    return all_methods,pd.DataFrame(validations)


def read_fraction(d,indices,assay):
    t=read(TAB/f'me1_blocks_{assay}_counts.tsv.gz')
    q=t[t['mode'].eq('map30')].reset_index(drop=True)
    assert q.block.equals(d.block) and q.bp.equals(d.bp)
    meta=read(TAB/f'coding_{assay}_libraries.tsv')
    counts=q[meta.key].to_numpy(dtype='i8')
    area=q.bp.to_numpy(dtype='i8')
    h,l,_,_=indices
    a=counts[h]*area[l,None]
    b=counts[l]*area[h,None]
    share=100.*np.divide(a,a+b,out=np.full(a.shape,.5),where=(a+b)>0)
    order=50.*(1.+np.sign(a-b))
    return {'share':share,'ordering':order},meta


def decompose(old,new,v0,v1,fn,same):
    # Bootstrap draws always recompute the two normalizing denominators,
    # so the identity also holds for every resampled chromosome set.
    def average(w,x):
        assert w.sum()>0
        return w@x/w.sum(),fn(w[:,None]*x)/fn(w[:,None])
    def addition(a,b,r=1.,s=1.):
        return (r*a[0]+s*b[0],r*a[1]+s*b[1])
    z0=average(old,v0)
    z1=average(new,v1)
    c=addition(z1,z0,1.,-1.)
    select=addition(average(new,v1-v0),average(old,v1-v0),.5,.5)
    weights=addition(average(new,v1+v0),average(old,v1+v0),.5,-.5)
    for x,y in zip(c,addition(select,weights),strict=True):
        np.testing.assert_allclose(x,y,atol=1.e-8)
    result={'usual':z0,'alternative':z1,'difference':c,'selection_contribution':select,
            'weight_contribution':weights}
    for status,mask in [('same',same),('different',~same)]:
        w=(old+new)*mask/2.
        result[status+'_usual']=average(w,v0)
        if status=='same':
            np.testing.assert_array_equal(v0[mask],v1[mask])
        else:
            result[status+'_alternative']=average(w,v1)
            result[status+'_difference']=average(w,v1-v0)
            np.testing.assert_allclose(result[status+'_difference'][0]*w.sum(),select[0],atol=1.e-9)
    return result


def run():
    d,raw,_,_,_=inputs('map30','initial')
    select,valid=choices(d,raw)
    summary=read(TAB/'position_scales_estimates.tsv')
    write(valid,TAB/'position_components_held.tsv')
    base=select['usual']
    va={age:read_fraction(d,base,age) for age in ['early','adult']}
    fn=chromosome_draws(base[3])
    rows=[];samples=[];pairs_table=[]
    for method in METHODS[1:]:
        current=select[method]
        np.testing.assert_array_equal(base[3],current[3])
        same_high=current[0]==base[0]
        same_low=current[1]==base[1]
        same=same_high&same_low
        switch=(current[1]==base[0])&(current[0]==base[1])
        labels=np.select([same,same_high,same_low,switch],['same','new_low','new_high','reversed'],default='new_both')
        for status in ['same','new_low','new_high','reversed','new_both']:
            tested=labels==status
            pairs_table.append(dict(method=method,choice=status,assignments=int(tested.sum()),total=len(tested),
                     usual_mass=base[2]@tested,alternative_mass=current[2]@tested))
        fits={}
        for age in ['early','adult']:
            vb,meta=read_fraction(d,current,age)
            assert va[age][1].key.equals(meta.key)
            for stat in ['share','ordering']:
                profile=decompose(base[2],current[2],va[age][0][stat],vb[stat],fn,same)
                for k,(v,bootstrap) in profile.items():
                    fit=summarize(v,bootstrap,meta)
                    if k in ['usual','alternative','difference']:
                        tag='usual' if k=='usual' else method
                        label='minus_usual' if k=='difference' else 'absolute'
                        expected=summary[(summary.method==tag)&(summary.comparison==label)&
                                   (summary.statistic==stat)&(summary.age==age)].iloc[0]
                        for col in ['estimate','low','high','chr_low','chr_high']:
                            np.testing.assert_allclose(fit[0][col],expected[col],atol=1.e-8)
                    fits[stat,k,age]=fit
                    key=dict(method=method,part=k,statistic=stat,age=age)
                    rows.append(dict(**key,**fit[0]))
                    samples.append(pd.DataFrame(dict(key=meta.key,collection=meta.collection,
                         sex=meta.sex,condition=meta.condition,level=v)).assign(**key))
        for stat,k,age in fits:
            if age!='early':
                continue
            f=interaction(fits[stat,k,'early'],fits[stat,k,'adult'])
            rows.append(dict(method=method,part=k,statistic=stat,age='adult_minus_early',**f))
    t=pd.DataFrame(rows)
    write(t,TAB/'position_components_summary.tsv')
    write(pd.DataFrame(pairs_table),TAB/'position_components_agreement.tsv')
    write(pd.concat(samples,ignore_index=True),TAB/'position_components_samples.tsv.gz')
    print(valid.groupby(['method','scale'])[['selected','control','verified','weighted_positive']].mean().round(5).to_string())
    print(pd.DataFrame(pairs_table).round(4).to_string(index=False))
    print(t[(t.statistic=='share')&(t.age=='adult')][
      ['method','part','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
