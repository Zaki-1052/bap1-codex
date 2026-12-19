# reviews/mixture_critique/occupancy.py
"""A hypothesized source in adult mutant DNA need not have been common at P12."""
import numpy as np
import pandas as pd
from measurements import ACQ,OUT,read,save
from heldout import BOOT


def check_rankings():
    # The compact table contains all four previously held-out genotype differences
    # for each window. Swapping the adult holdout recovers the discovery effect.
    compact=pd.read_parquet(ACQ/'windows.parquet',use_threads=False)
    compact['chrom']=compact.chrom.str[3:].astype(int)
    ranked=read(OUT/'ranks.tsv.gz')
    summaries=[]
    for (s,arm),f in ranked.groupby(['screen','arm']):
        a=compact.flag_both&~compact.flag_ac_loss
        b=compact.flag_ac_loss&~compact.flag_both
        subset=compact[(a if arm=='A' else b)&compact['gain'+str(s)]]
        assert len(subset)==len(f)
        paired=f.merge(subset,on=['chrom','start'],validate='1:1').sort_values('rank')
        assert len(paired)==len(f)
        sign=-1 if arm=='A' else 1
        train=str(s)[0]+str(3-int(str(s)[1]))
        test=paired['total_adult'+str(s)].to_numpy(float)
        training=paired['total_adult'+train].to_numpy(float)
        np.testing.assert_allclose(training,paired.training_delta,atol=1e-5,rtol=0)
        for pct in [100,50,20,10,5]:
            n=int(np.ceil(len(f)*pct/100))
            if n<len(f):assert (training[:n]*sign).min()>=(training[n:]*sign).max()
            y=test[:n]*sign
            idx=paired.chrom.values[:n]-1
            x=np.column_stack([np.ones(n),y,y>0,y>=5,y<=-5,np.abs(y)<5,y>=20])
            counts=np.vstack([np.bincount(idx,weights=z,minlength=19) for z in x.T]).T
            draw=BOOT@counts
            means=draw[:,1:]/draw[:,:1]
            for j,name in enumerate(['signed_mean','positive','at_least5','opposite5','within5','at_least20']):
                lo,hi=np.quantile(means[1:,j],[.025,.975])
                summaries.append(dict(screen=s,arm=arm,pct=pct,n=n,term=name,value=means[0,j],low=lo,high=hi,
                            hits=int(draw[0,j+1]) if j else None))
    out=save(summaries,'rank_check.tsv')
    print('Crosschecked rankings and effect sizes')
    print(out[(out.pct.isin([100,10]))&out.term.isin(['signed_mean','at_least5','opposite5'])].round(4).to_string(index=False))


def limits(data):
    # Columns are adult control, adult mutant and P12 controls.
    c=data[:,:,0]
    d=data[:,:,1]-c
    early=data[:,:,2]
    assert np.all((c>0)&(c<100)&(early>0)&(early<100))
    lower=np.maximum(-d/c,d/(100-c)).max(axis=1)
    assert np.all((lower>0)&(lower<=1))
    output={'minimum_replacement':lower}
    for name,f in [('minimum',lower),('all',np.ones(len(lower)))]:
        source=c+d/f[:,None]
        assert source.min()>-1e-6 and source.max()<100+1e-6
        # If H is the unknown P12 fraction, H*X <= P and H*(100-X) <= 100-P.
        h=1/np.maximum(source/early,(100-source)/(100-early)).max(axis=1)
        assert h.max()<=1 and h.min()>0
        output[name+'_P12_max']=h
        output[name+'_enrichment_min']=f/h
        output[name+'_required_A']=source[:,0]
        output[name+'_required_B']=source[:,1]
        np.testing.assert_allclose(c*(1-f[:,None])+source*f[:,None],data[:,:,1],rtol=1e-9)
        if np.all(h<1):
            left=(early-h[:,None]*source)/(1-h[:,None])
            assert left.min()>=-1e-6 and left.max()<=100+1e-6
    assert np.all(output['minimum_enrichment_min']<=output['all_enrichment_min']+1e-8)
    return output


def occupancy():
    raw=read(OUT/'chromosome_sums.tsv.gz')
    raw=raw[(raw.spec=='all')&(raw.assay=='evoC')&(raw.unit=='mean')]
    records=[]
    for pct,f in raw.groupby('pct'):
        groups=[]
        for s,g in f.groupby('screen'):
            means=[]
            for arm in ['A','B']:
                t=g[g.panel==arm].set_index('chrom').loc[np.arange(1,20),['windows','ctrl','mut','early']]
                u=BOOT@t.to_numpy()
                means.append(u[:,1:]/u[:,:1])
            groups.append((s,np.stack(means,axis=1)))
        groups.append(('mean',np.mean(np.stack([z for s,z in groups]),axis=0)))
        for screen,y in groups:
            for name,v in limits(y).items():
                lo,hi=np.quantile(v[1:],[.025,.975])
                records.append(dict(pct=pct,screen=screen,term=name,value=v[0],low=lo,high=hi))
    ans=save(records,'occupancy.tsv')
    print(ans[(ans.screen=='mean')&ans.pct.isin([100,10])].round(4).to_string(index=False))


if __name__=='__main__':
    check_rankings()
    occupancy()
