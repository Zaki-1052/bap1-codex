# investigations/polycomb/code/residue_increment.py
"""Check whether a third confirmation changes the RNA comparison in all 144 partitions."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write
from residue_genes import sources,rna
from residue_rotations import (OTHER,estimates,fit,assignments,sensitivity,
                               BalanceFailure,PerfectSeparationWarning)
from side_evidence import chromosome_draws
from substrate import frequencies


def main():
    z,s,raw,prior=sources('initial')
    d=read(TAB/'residue_genes_initial_locations.tsv').set_index('landmark').loc[z.landmark].reset_index()
    assert d.id10.equals(z.id10)
    readouts=estimates(d,s,raw)[['early','adult','age','down','up','gene_model']]
    source=read(TAB/'residue_rotation_codes.tsv.gz').set_index('landmark').loc[d.landmark]
    first=read(TAB/'residue_rotation_weights.tsv.gz')
    first=first[first.population=='all']
    fn=chromosome_draws(d.chrom.to_numpy())
    labels=[];errors=[];summaries=[];unadjusted=[];allw=[];results=[];libraries=[];events=[]
    panels=list(assignments(d))
    for k,(mark,matched) in OTHER.items():
        sets={name:[] for name in ['direct','matched','plus']}
        for tag,bits,details in panels:
            a=tag['split']
            np.testing.assert_array_equal(source[f'code_{a}'],bits)
            positive=bits==7;comparison=bits==k
            linked=dict(contrast=mark,**tag,n_high=positive.sum(),n_low=comparison.sum())
            assert positive.sum()>0 and comparison.sum()>0
            # Count the raw comparison in every partition, including those
            # with too little support for the additional adjusted model.
            opp,one=details[k]
            h=d[positive];l=d[comparison]
            diff=readouts[positive].mean(axis=0)-readouts[comparison].mean(axis=0)
            unadjusted.append(dict(**linked,down_high=h.adult_genotype_down.sum(),
                     down_low=l.adult_genotype_down.sum(),opposite=(opp&comparison).sum(),
                     one_of_two=(one&comparison).sum(),**dict(diff)))
            for rule in sets:
                key=dict(**linked,method=rule)
                try:
                    w,stats=fit(d,positive,comparison,rule,matched)
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    errors.append(dict(**key,why=str(err)))
                    continue
                if a==0:
                    f=first[(first.reference=='without_'+mark)&(first.method==rule)].set_index('landmark')
                    np.testing.assert_allclose(w,f.loc[d.landmark,['higher','comparison']],atol=1.e-8)
                check=sensitivity(readouts,w)
                if rule=='direct':
                    for field in readouts:
                        np.testing.assert_allclose(check[field],diff[field],atol=1.e-8)
                labels.append(dict(**key,**stats,**check))
                sets[rule].append(w)
        for name,solutions in sets.items():
            tag=dict(criterion=mark,method=name)
            v=pd.DataFrame([row for row in labels if row['method']==name and row['contrast']==mark])
            assert len(v)==len(solutions)
            info=dict(**tag,available=len(v),planned=144)
            if len(v):
                for field in ['n_high','n_low','upper_ess','lower_ess','adult','age','down','adult_largest']:
                    for part,summary in [('minimum',np.min),('median',np.median),('maximum',np.max)]:
                        info[field+'_'+part]=summary(v[field].to_numpy())
                info['adult_negative']=int((v.adult<0).sum())
                info['age_negative']=int((v.age<0).sum())
                info['adult_negative_after_omitting_any_one']=int((v.adult_largest<0).sum())
            summaries.append(info)
            if len(solutions)!=144:
                print('No complete average',mark,name,len(solutions),flush=True)
                continue
            w=np.mean(solutions,axis=0)
            assert (fn(w)>0).all()
            allw.append(pd.DataFrame(dict(landmark=d.landmark,id10=d.id10,
                             higher=w[:,0],comparison=w[:,1])).assign(**tag))
            rows,obs=rna(d,s,raw,prior,w,fn,tag)
            results.extend(rows);libraries.extend(obs)
            for field in ['adult_genotype_down','adult_genotype_up','early_genotype_down','genotype_age_interaction_down']:
                event=d[field].to_numpy(dtype=float)
                q,_=frequencies(d,w,event,dict(**tag,event=field),fn)
                events.append(q)
            print('Verified all',mark,name,flush=True)
    assert len(labels)+len(errors)==144*3*3
    assert len(unadjusted)==144*3
    miss=pd.DataFrame(errors) if errors else pd.DataFrame(columns=['contrast','split','method','why'])
    t=pd.DataFrame(summaries)
    for name,table in [('support.tsv',t),('partitions.tsv.gz',pd.DataFrame(labels)),
         ('direct.tsv',pd.DataFrame(unadjusted)),('unsupported.tsv',miss)]:
        write(table,TAB/('residue_increment_'+name))
    print(t[['criterion','method','available','adult_negative','adult_minimum','adult_median','adult_maximum',
             'age_negative','age_median']].round(4).to_string(index=False),flush=True)
    if len(results):
        r=pd.DataFrame(results)
        for name,table in [('effects.tsv',r),('weights.tsv.gz',pd.concat(allw,ignore_index=True)),
             ('samples.tsv.gz',pd.concat(libraries,ignore_index=True)),('events.tsv',pd.DataFrame(events))]:
            write(table,TAB/('residue_increment_'+name))
        print(r[(r.arm=='difference')&(r.library_set=='held')][
           ['criterion','method','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
