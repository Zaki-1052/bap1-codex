# investigations/noncg/code/position_summary.py
"""Estimate signal profiles of opposite observed site changes and their local contrasts."""
from position import OUT,AUT,DIST
import pandas as pd
import numpy as np
from scipy.stats import t

def per_chromosome(tab):
    org=tab.assign(local='all')
    nc=tab.loc[tab.local=='noCG401']
    keys=['chr','method','comparison','signal','distance','context','local','sign']
    f=pd.concat([org,nc],ignore_index=True).groupby(keys,observed=True)[['n','mass','weighted_signal']].sum().reset_index()
    f['chrom']=f.chr.str.removeprefix('chr').astype(int)
    # Each row is a genotype pair on one chromosome, or one within-genotype control pair.
    f['contrast']=np.select([f.comparison.eq('01'),f.comparison.eq('23')],['ctrl','mut'],default='genotype')
    return f

def compute(f):
    keys=['method','signal','distance','context','local','contrast','comparison','sign']
    # Process each assay and each profile jointly; create all leave-one-chromosome estimates.
    w=f.pivot(index=keys,columns='chrom',values=['mass','weighted_signal','n']).sort_index(axis=1)
    n=w['n'].fillna(0).to_numpy()
    mass=w['mass'].fillna(0).to_numpy()
    v=w['weighted_signal'].fillna(0).to_numpy()
    assert mass.shape[1]==19
    den=mass.sum(1)
    vec=np.c_[v.sum(1),v.sum(1)[:,None]-v]
    denoms=np.c_[den,den[:,None]-mass]
    val=vec/denoms
    x=pd.DataFrame(val,index=w.index,columns=['est']+AUT)
    x['mass']=den
    x['n']=n.sum(1)
    xp=x.xs('positive',level='sign')
    xn=x.xs('negative',level='sign')
    delta=xp[['est']+AUT]-xn[['est']+AUT]
    assert np.isfinite(delta.to_numpy()).all()
    p=delta.copy()
    p['n_positive']=xp.n;p['n_negative']=xn.n
    p['mass_positive']=xp.mass;p['mass_negative']=xn.mass
    p['positive_avg']=xp.est;p['negative_avg']=xn.est
    p=p.reset_index()
    # Equal pair weights despite unequal depth. No independent biological observations are gained.
    avg=p.groupby(keys[:-2],observed=True)[['est']+AUT].mean().reset_index()
    pair_path=OUT/'position_pair_profiles.tsv.gz'
    p.drop(columns=AUT).to_csv(pair_path,sep='\t',index=False,float_format='%.10g')
    return avg

def add_jack(d):
    vals=d[AUT].to_numpy()
    d=d.drop(columns=AUT).copy()
    d['jack_chr_se']=np.sqrt(18*np.var(vals,axis=1))
    d['jack_low']=d.est-1.96*d.jack_chr_se
    d['jack_high']=d.est+1.96*d.jack_chr_se
    d['min_leave_chr']=np.min(vals,axis=1)
    d['max_leave_chr']=np.max(vals,axis=1)
    return d

def local_diff(avg):
    keys=['method','signal','context','local','contrast']
    delta=avg.set_index(keys)
    rows=[]
    for label,center,edge in [('bin',[0],[500,1000]),('focal',[0,50,100],[500,600,750,1000]),('narrow',[0,50],[150,200,250]),('broad',[0,50,100],[5000,7500,10000])]:
        z=avg.loc[avg.distance.isin(center)].groupby(keys)[['est']+AUT].mean()-avg.loc[avg.distance.isin(edge)].groupby(keys)[['est']+AUT].mean()
        pure=z.reset_index()
        a=pure[pure.context=='CAC'].set_index(['method','signal','local','contrast'])[['est']+AUT]
        rows.append(pure.assign(measure=label))
        for ctx in ['CTC','CAT','CAA','CAG','CC']:
            b=pure[pure.context==ctx].set_index(['method','signal','local','contrast'])[['est']+AUT]
            if len(b):
                diff=(a-b).reset_index()
                rows.append(diff.assign(context='CAC_minus_'+ctx,measure=label))
    return pd.concat(rows,ignore_index=True)

if __name__=='__main__':
    d=pd.read_parquet(OUT/'position_profiles.parquet')
    f=per_chromosome(d)
    avg=compute(f)
    p=add_jack(avg)
    p.to_csv(OUT/'position_average.tsv.gz',sep='\t',index=False,float_format='%.9g')
    x=add_jack(local_diff(avg))
    x.to_csv(OUT/'position_local_difference.tsv',sep='\t',index=False,float_format='%.9g')
    y=x.query("measure=='focal' and contrast=='genotype' and signal=='adult_gst' and local=='all'")
    print(y.round(5).to_string(index=False))
    print(p.query("distance in (0, 50, 100, 200, 500, 1000, 5000) and context in ('CAC','CTC','CAT','CAG','mCG','hCG') and local=='all' and contrast=='genotype' and signal=='adult_gst'").pivot_table(index=['method','context'],columns='distance',values='est').round(5))
