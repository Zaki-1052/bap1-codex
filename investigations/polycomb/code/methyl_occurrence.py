# investigations/polycomb/code/methyl_occurrence.py
"""Count the outcomes of the illustrated disjoint assignment and assess the pooled arm frequencies."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write
from methyl_disjoint import ARM,source,nominate
from side_evidence import chromosome_draws

PAIRS=[(0,3),(1,2),(0,1),(2,3),(0,2),(1,3)]


def admissions(d,scope,m,k,follow):
    x,group,key=next(nominate(d,m,k,follow,scope))
    assert key['split']==key['fold']==0 and key['choose_m']=='1,3' and key['choose_k']=='1,4'
    tab=read(TAB/f'methyl_disjoint_{scope}_assignments.tsv.gz')
    z=tab[tab.split.eq(0)&tab.fold.eq(0)].set_index('group').loc[ARM]
    np.testing.assert_array_equal(z.n,np.bincount(group))
    np.testing.assert_allclose(z.threshold_k,key['threshold_k'],atol=1.e-10)
    np.testing.assert_allclose(z.threshold_m,key['threshold_m'],atol=1.e-10)
    act=d[['landmark','chrom','center']].copy()
    act['arm']=np.asarray(ARM)[group]
    raw=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert raw.primary.all()
    assert np.all(raw['new_site'].eq(d.relative_new))
    for col in ['gain','loss','large_gain','large_loss','above','below','uncertain','untested','new_site']:
        assert raw[col].notna().all()
        act[col]=raw[col].astype(bool)
    assert act[['above','below','uncertain','untested']].sum(axis=1).eq(1).all()
    act['positive']=raw.logFC.gt(0)
    act['negative']=raw.logFC.lt(0)
    act['no_call']=~(act.gain|act.loss|act.untested)
    assert np.all(act[['gain','loss','no_call','untested']].sum(axis=1)==1)
    if scope=='genes':
        gene=read(TAB/'timing_genes.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
        assert gene.log2_adult_genotype.notna().all()
        act['RNA_gain']=gene.log2_adult_genotype.gt(0)&gene.padj_adult_genotype.lt(.05)
        act['RNA_loss']=gene.log2_adult_genotype.lt(0)&gene.padj_adult_genotype.lt(.05)
        act['RNA_no_call']=~(act.RNA_gain|act.RNA_loss)
        act['RNA_down_half']=gene.log2_adult_genotype.lt(-.5)
        act['RNA_up_half']=gene.log2_adult_genotype.gt(.5)
        act['RNA_negative']=gene.log2_adult_genotype.lt(0.)
        act['RNA_positive']=gene.log2_adult_genotype.gt(0.)
    outcomes=act.columns[4:].to_list()
    assert np.isin(act[outcomes].to_numpy(),[True,False]).all()
    act['me1_chosen']=x.selected_m
    act['me1_check']=x.checked_m
    act['k36_chosen']=x.selected_k
    act['k36_check']=x.checked_k
    act['H3K27me3']=raw.logFC
    if scope=='genes':
        act['gene']=gene.name
        act['RNA_change']=gene.log2_adult_genotype
    return act,outcomes,group


def compute(scope):
    d,m,k,follow=source(scope)
    q,columns,groups=admissions(d,scope,m,k,follow)
    raw=read(TAB/f'methyl_keys_{scope}.tsv')
    assert raw.landmark.equals(d.landmark)
    y=q[columns].to_numpy(dtype='f8')
    write(q,TAB/f'methyl_occurrence_{scope}_illustration.tsv')
    freq=[];comp=[]
    draw=chromosome_draws(d.chrom.to_numpy())
    for tag,w in [('illustration',np.eye(4)[groups]),('combined',raw[ARM].to_numpy())]:
        w=w/w.sum(axis=0)
        h=w.T@y
        mass=draw(w)
        assert np.min(mass)>0
        boots=np.stack([draw(y*w[:,j,None])/mass[:,j,None] for j in range(4)],axis=1)
        for i,arm in enumerate(ARM):
            pos=w[:,i]>0
            count=y[pos].sum(axis=0).astype('i8')
            if tag=='illustration':
                np.testing.assert_allclose(count/pos.sum(),h[i])
            for j,field in enumerate(columns):
                a,b=np.quantile(boots[:,i,j],[.025,.975])
                freq.append(dict(population=scope,choice=tag,arm=arm,outcome=field,
                       n_positions=pos.sum(),n_events=count[j],ess=1./(w[:,i]@w[:,i]),
                       weight=h[i,j],ci_low=a,ci_high=b))
        for first,other in PAIRS:
            for j,field in enumerate(columns):
                first_weight=h[first,j]
                other_weight=h[other,j]
                difference=boots[:,first,j]-boots[:,other,j]
                a,b=np.quantile(difference,[.025,.975])
                ratio=lo=hi=np.nan
                bad=int((boots[:,other,j]==0.).sum())
                if other_weight>0.:
                    ratio=first_weight/other_weight
                    if bad==0 and first_weight>0.:
                        lo,hi=np.quantile(boots[:,first,j]/boots[:,other,j],[.025,.975])
                comp.append(dict(population=scope,choice=tag,first=ARM[first],other=ARM[other],
                    outcome=field,rate_first=first_weight,rate_other=other_weight,
                    difference=first_weight-other_weight,low=a,high=b,ratio=ratio,ratio_low=lo,ratio_high=hi,
                    zero_denominators=bad))
    return freq,comp


if __name__=='__main__':
    frequency=[];comparison=[]
    for population in ['main','genes']:
        a,b=compute(population)
        frequency.extend(a);comparison.extend(b)
    f=pd.DataFrame(frequency)
    write(f,TAB/'methyl_occurrence_frequencies.tsv')
    write(pd.DataFrame(comparison),TAB/'methyl_occurrence_comparisons.tsv')
    print(f.query("choice=='illustration' and outcome in ['gain','loss','new_site','RNA_gain','RNA_loss']")[
              ['population','arm','outcome','n_positions','n_events','weight','ci_low','ci_high']].round(4).to_string(index=False))

