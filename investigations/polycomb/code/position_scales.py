# investigations/polycomb/code/position_scales.py
"""Check sensitivity of the position comparison to scales of the exposure and the outcome."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from helpers import TAB,read,write
from me1_within import inputs,interaction
from pair_shares import difference
from side_contribution import fraction_ols,chromosome_draws
from within_orientation import balanced,features,nominate


def positive_subset(d,raw):
    eligible=d.expressed&d.internal
    sufficient=d.groupby('id').internal.transform('sum').ge(2)
    used=eligible&sufficient
    assert d.loc[used,'id'].nunique()==1451 and used.sum()==11509
    has_zero=used&(raw['k36']<=0).any(axis=1)
    drop=d.loc[has_zero,'id'].unique()
    print('Excluding genes with a nonpositive K36 block in any library',len(drop),drop.tolist(),flush=True)
    return used&~d.id.isin(drop)


def scaled(x,label):
    assert np.all(x>0)
    if label=='usual':
        return np.log2(1.+x)
    if label=='pure_log':
        return np.log2(x)
    assert label=='rank'
    return (rankdata(x,method='average',axis=0)-.5)/len(x)


def outcomes(h,l,weights,k,meta,raw,areas,draw):
    # Rows are 36 x genes. Evaluate the comparison in each pair first.
    results={}
    mass=weights.sum(axis=0)
    assert np.min(mass)>0 and np.isclose(mass.sum(),1.)
    ties={}
    for age in ['early','adult']:
        s=meta[age]
        y=raw[age][k]
        reads=y*s.map30.to_numpy()[None,:]*areas[:,None]/1.e9
        np.testing.assert_allclose(reads,np.rint(reads),atol=1.e-6)
        reads=np.rint(reads).astype('i8')
        # Cross-multiply counts and retained lengths to detect exact ties.
        u=reads[h]*areas[l,None]
        v=reads[l]*areas[h,None]
        frac=100.*np.divide(u,u+v,out=np.full(u.shape,.5,dtype='f8'),where=(u+v)>0)
        check=100.*np.divide(y[h],y[h]+y[l],out=np.full_like(frac,.5),where=(y[h]+y[l])>0.)
        np.testing.assert_allclose(frac,check,atol=1.e-10)
        event=50.*(1.+np.sign(u-v))
        ties[age]=np.einsum('sg,sgk->k',weights,(u==v).astype(float))
        for kind,z in [('share',frac),('ordering',event)]:
            by_gene=np.einsum('sg,sgk->gk',weights,z)/mass[:,None]
            r=fraction_ols(by_gene,mass,s,draw)
            np.testing.assert_allclose(r[2],np.einsum('sg,sgk->k',weights,z),atol=1.e-8)
            results[age,kind]=r
    return results,ties


def run():
    d,raw,meta,logs,_=inputs('map30','initial')
    keep=positive_subset(d,raw).to_numpy()
    x=d[keep].reset_index(drop=True)
    x['first']=False;x['last']=False
    n=x.id.nunique()
    assert x.internal.all() and x.expressed.all() and x.groupby('id').size().min()>=2
    actual=raw['k36'][keep]
    original=read(TAB/'pair_shares_initial_positions.tsv.gz')
    support=[];weights_out=[];stats=[];records=[]
    # Rank differences are discrete and all eligible blocks of one gene
    # can tie in a particular nomination. Use the intersection for all
    # 108 comparisons. Keep the rank distribution of the positive pool.
    transformed={method:scaled(actual,method) for method in ['usual','pure_log','rank']}
    excluded=[]
    for method,values in transformed.items():
        for info,h,l,chosen,_,_ in nominate(x,{'k36':values},'internal','k36'):
            assert len(h)==len(l)
            for gene in sorted(set(x.id)-set(x.id.iloc[h])):
                ii=x.id.eq(gene).to_numpy()
                assert np.unique(chosen[ii].round(10)).size==1
                excluded.append(dict(method=method,split=info['split'],gene=gene,blocks=ii.sum()))
    omitted=pd.DataFrame(excluded,columns=['method','split','gene','blocks'])
    write(omitted,TAB/'position_scales_ties.tsv')
    use=~x.id.isin(omitted.gene).to_numpy()
    print('Genes without distinct extrema in at least one assignment',omitted.gene.nunique(),flush=True)
    assert omitted.gene.nunique()<.05*n
    keep[np.flatnonzero(keep)]=use
    x=x[use].reset_index(drop=True)
    n=x.id.nunique()
    for method,full_scale in transformed.items():
        values=full_scale[use]
        if method=='usual':
            np.testing.assert_allclose(values,logs['k36'][keep],atol=1.e-8)
        else:
            multiplier=2.**np.linspace(-1.5,1.5,actual.shape[1])
            sensitivity=scaled(actual*multiplier,method)[use]
            if method=='pure_log':
                np.testing.assert_allclose((sensitivity-values).std(axis=0),0.,atol=1.e-9)
            else:
                np.testing.assert_array_equal(values,sensitivity)
        high=[];low=[];weight=[]
        for info,h,l,chosen,control,held in nominate(x,{'k36':values},'internal','k36'):
            assert len(h)==n and len(l)==n
            design=features(x,control,'sequence','none',[],'initial')
            w,a=balanced(x,h,l,design)
            idx=int(info['split'])
            q=original[original.split.eq(idx)].set_index('gene').loc[x.id.to_numpy()[h]]
            upper=x.block.to_numpy()[h];lower=x.block.to_numpy()[l]
            same_h=q.high.to_numpy()==upper;same_l=q.low.to_numpy()==lower
            if method=='usual':
                assert same_h.all() and same_l.all()
                if n==1451:
                    np.testing.assert_allclose(w[h,0],q.sequence_none_raw,atol=1.e-8)
            record=dict(method=method,**info,**a,same_high=same_h.sum(),same_low=same_l.sum(),
                       same_pair=(same_h&same_l).sum(),selected_gap=w[h,0]@(chosen[h]-chosen[l]),
                       held=w[h,0]@(held[h]-held[l]),
                       held_fraction=w[h,0]@((held[h]-held[l]).round(10)>0),
                       held_tie=w[h,0]@((held[h]-held[l]).round(10)==0))
            support.append(record)
            weights_out.append(pd.DataFrame(dict(id=q.index,high=upper,low=lower,weight=w[h,0],
                   split=idx,method=method,held_gap=held[h]-held[l])))
            high.append(h);low.append(l);weight.append(w[h,0]/36.)
        u=np.array(high);l=np.array(low);weights=np.array(weight)
        assert weights.shape==u.shape==l.shape==(36,n)
        assert np.all(x.id.to_numpy()[u]==x.id.to_numpy()[u[0]]) and np.all(x.id.to_numpy()[u]==x.id.to_numpy()[l])
        draw=chromosome_draws(x.chrom.to_numpy()[u[0]])
        effect,ties=outcomes(u,l,weights,keep,meta,raw,x.bp.to_numpy(),draw)
        if method=='usual':
            reference=effect
        for which in ['share','ordering']:
            for sign in ['absolute','minus_usual']:
                if method=='usual' and sign=='minus_usual':
                    continue
                key=dict(method=method,n=n,statistic=which,comparison=sign)
                parts=[]
                for age in ['early','adult']:
                    s=meta[age]
                    r=effect[age,which]
                    if sign=='minus_usual':
                        r=difference(r,reference[age,which],s)
                    parts.append(r)
                    stats.append(dict(**key,age=age,**r[0]))
                    sample=s[['key','condition','collection','sex']].assign(score=r[2],tie_fraction=ties[age])
                    records.append(sample.assign(**key,age=age))
                stats.append(dict(**key,age='adult_minus_early',**interaction(*parts)))
        print('Measured',method,n,'genes',flush=True)
    estimates=pd.DataFrame(stats)
    ledger=pd.DataFrame(support)
    write(estimates,TAB/'position_scales_estimates.tsv')
    write(ledger,TAB/'position_scales_support.tsv')
    write(pd.concat(weights_out,ignore_index=True),TAB/'position_scales_pairs.tsv.gz')
    write(pd.concat(records,ignore_index=True),TAB/'position_scales_samples.tsv.gz')
    print(ledger.groupby('method')[['same_pair','held','held_fraction','ess']].mean().round(4).to_string())
    print(estimates[['method','statistic','comparison','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
