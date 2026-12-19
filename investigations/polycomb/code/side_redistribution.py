# investigations/polycomb/code/side_redistribution.py
"""Check whether within-site changes concentrate in the same spatial band used for orientation."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write
from side_contribution import REGIONS,metadata,signals,summed,fraction_ols,chromosome_draws,interaction


def selections(d):
    source=read(TAB/'side_refit_weights.tsv.gz')
    for scope in ['complete','within_gene']:
        for chosen in REGIONS:
            f=source[(source.scope==scope)&(source.region==chosen)]
            assert f.landmark.is_unique
            w=f.set_index('landmark').reindex(d.landmark,fill_value=0.)[['left','right']].to_numpy()
            np.testing.assert_allclose(w.sum(axis=0),[.5,.5])
            yield scope,chosen,w


def run():
    d=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center']]
    meta=metadata()
    mode,keys,y,_=next(signals('raw',d))
    assert mode=='map30' and keys==meta['early'].key.to_list()+meta['adult'].key.to_list()
    reference=read(TAB/'side_contribution_fixed.tsv')
    results=[];libraries=[];miss=[]
    for scope,chosen,w in selections(d):
        active=w.sum(axis=1)>0
        for other in [None]+[name for name in REGIONS if name!=chosen]:
            locations=[chosen] if other is None else [chosen,other]
            m={k:summed(w,y,k) for k in locations}
            totals={k:v.sum(axis=1) for k,v in m.items()}
            for zero in ['half','observed']:
                key=dict(scope=scope,region=chosen,other=other or 'none',zero=zero)
                ok=active.copy()
                if zero=='observed':
                    # Use only sites having fragments in the two-sided pair
                    # in every library, in both regions when comparing regions.
                    ok &= np.column_stack(list(totals.values())).min(axis=1)>0.
                mass=w[ok].sum(axis=1)
                if ok.sum()<50 or d.chrom[ok].nunique()<5:
                    miss.append(dict(**key,n=ok.sum(),n_all=active.sum()))
                    continue
                key.update(n=ok.sum(),n_all=active.sum(),retained=mass.sum())
                wt=mass/mass.sum()
                draw=chromosome_draws(d.chrom.to_numpy()[ok])
                def share(k):
                    v=totals[k][ok]
                    h=m[k][ok,0]
                    a=100.*np.divide(h,v,out=np.full_like(h,.5),where=v>0)
                    assert np.all((a>=0)&(a<=100.))
                    return a
                signal=share(chosen)
                if other is not None:
                    signal=signal-share(other)
                profiles={}
                for age,part in zip(['early','adult'],np.split(signal,2,axis=1),strict=True):
                    s=meta[age]
                    x=fraction_ols(part,wt,s,draw)
                    profiles[age]=x
                    libraries.append(pd.DataFrame(dict(sample=s.key,collection=s.collection,
                           condition=s.condition,measure=x[2],age=age)).assign(**key))
                    results.append(dict(**key,age=age,**x[0]))
                    if other is None:
                        r=reference[(reference.scope==scope)&(reference.region==chosen)&
                                     (reference['where']==chosen)&(reference.method==zero)&(reference.age==age)]
                        np.testing.assert_allclose(x[0]['estimate'],r.estimate.item(),atol=1.e-8)
                results.append(dict(**key,age='adult_minus_early',**interaction(profiles['early'],profiles['adult'])))
    out=pd.DataFrame(results)
    unknown=pd.DataFrame(miss) if miss else pd.DataFrame(columns=['scope','region','other','zero','n','n_all'])
    write(out,TAB/'side_redistribution_effects.tsv')
    write(pd.concat(libraries,ignore_index=True),TAB/'side_redistribution_samples.tsv.gz')
    write(unknown,TAB/'side_redistribution_unsupported.tsv')
    print(out.query("scope=='complete' and zero=='half' and age=='adult'")[
          ['region','other','n','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()

