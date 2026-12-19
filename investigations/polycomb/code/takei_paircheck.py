# investigations/polycomb/code/takei_paircheck.py
"""Test the change in measured response from assigning image groups with the other tissue sample."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write
from side_evidence import chromosome_draws,population_contrast
from side_inference import intervals
from age_interaction import estimate
from takei_sites import observed
from takei_predict import sites


def omitted(counts,h,l,scale):
    y=counts if scale=='ratio' else np.log2(counts+.25)
    upper=(h@y-h[:,None]*y)/(1-h[:,None])
    lower=(l@y-l[:,None]*y)/(1-l[:,None])
    assert np.isfinite(upper+lower).all()
    if scale=='ratio':
        assert np.min(upper)>0 and np.min(lower)>0
        z=np.log2(upper/lower)
    else:
        z=upper-lower
    return (z[:,12:]-z[:,8:12]).mean(axis=1)


def main():
    _,d,_=sites('median')
    assert len(d)==2476
    counts,order=observed(d,'map30')
    draw=chromosome_draws(d.chrom.to_numpy())
    records=[];influence=[];libraries=[]
    for source,prefix in [('assigned','takei_stratified'),('all','takei_allspots')]:
        q=read(TAB/f'{prefix}_weights.tsv.gz')
        f=read(TAB/f'{prefix}_effects.tsv')
        for label,x in q[q.rule.eq('conditional')].groupby('selection'):
            w=[]
            for rep in [1,2]:
                subset=x[x.assign_rep.eq(rep)].set_index('landmark')
                assert subset.index.is_unique and subset.index.isin(d.landmark).all()
                z=subset[['upper','lower']].reindex(d.landmark).fillna(0).to_numpy()
                np.testing.assert_allclose(z.sum(axis=0),np.ones(2),atol=1.e-8)
                w.append(z)
            together=dict(source=source,selection=label,n=len(d),n_first=(w[0].sum(axis=1)>0).sum(),
                    n_second=(w[1].sum(axis=1)>0).sum(),common=((w[0].sum(axis=1)>0)&(w[1].sum(axis=1)>0)).sum(),
                    mass_upper=np.minimum(w[0][:,0],w[1][:,0]).sum(),mass_lower=np.minimum(w[0][:,1],w[1][:,1]).sum(),
                    opposite_upper=np.minimum(w[0][:,0],w[1][:,1]).sum(),
                    opposite_lower=np.minimum(w[0][:,1],w[1][:,0]).sum())
            for scale in ['ratio','meanlog']:
                first=second=None
                for name,arms in [('one',w[0]),('two',w[1]),('average',np.mean(w,axis=0)),('two_minus_one',None)]:
                    if name=='two_minus_one':
                        val=second[0]-first[0]
                        boot=second[1]-first[1]
                        leave=second[2]-first[2]
                    else:
                        h,l=arms.T
                        val,boot=population_contrast(counts,h,l,draw,scale,pseudo=.25)
                        leave=omitted(counts,h,l,scale)
                    test=estimate([val[:8],val[8:]])
                    if name in ['one','two']:
                        idx=1 if name=='one' else 2
                        old=f[f.rule.eq('conditional')&f.selection.eq(label)&f['mode'].eq(scale)&f.assign_rep.eq(idx)]
                        assert len(old)==1
                        for k in ['early','adult','interaction','low','high']:
                            np.testing.assert_allclose(test[k],old[k].item(),atol=1.e-8)
                        if idx==1:
                            first=(val,boot,leave)
                        else:
                            second=(val,boot,leave)
                    effect=leave-test['adult']
                    keys=dict(source=source,selection=label,scale=scale,rule=name)
                    records.append(dict(**together,scale=scale,rule=name,**test,**intervals(boot,'all'),
                         min_leave=leave.min(),max_leave=leave.max(),max_influence=np.abs(effect).max(),
                         max_site=d.landmark.iat[np.abs(effect).argmax()]))
                    for i in np.argsort(-np.abs(effect),kind='stable')[:10]:
                        influence.append(dict(**keys,landmark=d.landmark.iat[i],bin_id=d.bin_id.iat[i],
                            original=test['adult'],omitted=leave[i],difference=effect[i],
                            first_upper=w[0][i,0],first_lower=w[0][i,1],second_upper=w[1][i,0],second_lower=w[1][i,1]))
                    for j,k in enumerate(order):
                        libraries.append(dict(**keys,key=k,summary=val[j],age='P12' if j<8 else 'adult',
                                             condition='ctrl' if j%8<4 else 'mut',rep=j%4+1))
    t=pd.DataFrame(records)
    print(t.query("source=='assigned' and scale=='ratio'")[
        ['selection','rule','n_first','n_second','mass_upper','mass_lower','adult','adult_low','adult_high',
         'adult_chr_low','adult_chr_high','min_leave','max_leave','max_site']].round(3).to_string(index=False))
    write(t,TAB/'takei_paircheck_effects.tsv')
    write(pd.DataFrame(influence),TAB/'takei_paircheck_influence.tsv')
    write(pd.DataFrame(libraries),TAB/'takei_paircheck_samples.tsv.gz')


if __name__=='__main__':
    main()
