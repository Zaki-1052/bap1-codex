# investigations/local_rna/depth_match.py
"""Monte Carlo detection sensitivity at equal unique autosomal fragment depth."""
from pathlib import Path
import numpy as np
import pandas as pd
from common import R,W,read,write
from summarize import get_membership

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
STORE=W/'retained/local_rna/tiles'
PANEL=R/'investigations/acquisition/results/windows.parquet'
SEED=2218
DRAWS=50


def indicators(n):
    c=n[:,::2];m=n[:,1::2]
    rc=c.sum(axis=1);rm=m.sum(axis=1)
    c5=(rc>=5)&((c>0).sum(axis=1)>=3)
    m5=(rm>=5)&((m>0).sum(axis=1)>=3)
    return {'ctrl_any':rc>0,'mut_any':rm>0,'ctrl_5in3':c5,'mut_5in3':m5,
            'zero_both':(rc==0)&(rm==0),'mut_repeat_only':(rc==0)&m5,'ctrl_repeat_only':(rm==0)&c5}


def run(count,groups,p,rng):
    n=np.asarray(count)
    assert n.dtype.kind in 'iu' and n.ndim==2 and n.shape[1]==14
    raw=indicators(n)
    trial={g:{k:[] for k in raw} for g in groups}
    for d in range(DRAWS):
        a=indicators(rng.binomial(n,p[None,:]))
        for label,idx in groups.items():
            for k,v in a.items():trial[label][k].append(int(v[idx].sum()))
    result=[]
    for label,idx in groups.items():
        for k,v in raw.items():
            z=trial[label][k]
            result.append(dict(group=label,n=len(idx),metric=k,raw=int(v[idx].sum()),draw_mean=np.mean(z),
                draw_q025=np.quantile(z,.025),draw_q975=np.quantile(z,.975),draws=DRAWS))
    return pd.DataFrame(result)


def main():
    meta=read(RES/'tile_normalization.tsv').set_index('public_name')
    depths=meta.unique_factor.to_numpy()
    assert meta.condition.tolist()==['ctrl','mut']*7
    p=depths.min()/depths
    rng=np.random.default_rng(SEED)
    sample=meta[['condition','size_factor','unique_factor']].copy()
    sample['thinning_fraction']=p
    write(sample.reset_index(),RES/'depth_match_samples.tsv')
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id').set_index('site_id')
    d=read(RES/'counts.tsv.gz')
    d['core']=d.plus_core+d.minus_core
    a=d.pivot(index='site_id',columns='sample',values='core').loc[sites.index,meta.index].to_numpy()
    g=get_membership().query('early==1 and late==1')
    sets={}
    for group,x in g.groupby('group'):
        for name,sel in [('all',np.ones(len(x),bool)),('distal',x.distal),
                         ('distal_intergenic_2kb',x.distal&sites.loc[x.index,'intergenic_2kb'])]:
            sets[group+'_'+name]=sites.index.get_indexer(x.index[sel])
    write(run(a,sets,p,rng),RES/'summit_depth_match.tsv')
    x=pd.read_parquet(PANEL)
    q=read(RES/'tile_context.tsv.gz').set_index('id')
    assert len(q)==len(x)
    counts=[]
    for name in meta.index:
        with np.load(STORE/(name+'.npz')) as data:counts.append(data['n'].sum(axis=1,dtype=np.int32))
    n=np.stack(counts,axis=1)
    sets={}
    for direction in ['gain','loss']:
        for flag in ['both','k4_alone','ring_alone','neither']:
            for name,sel in [('all',np.ones(len(x),bool)),
                 ('distal_outside',x.distal&~x.ring_tested),
                 ('distal_outside_intergenic_2kb',x.distal&~x.ring_tested&x.all_body.gt(2000))]:
                v=x[direction+'11']&x['flag_'+flag]&sel
                sets[direction+'11_'+flag+'_'+name]=np.flatnonzero(v)
    write(run(n,sets,p,rng),RES/'tile_depth_match.tsv')
    exposure=meta.groupby('condition').size_factor.sum().rename('total_size_factor')
    power=exposure.to_frame()
    power['zero_read_poisson_upper95']=-np.log(.05)/power.total_size_factor
    for rate in [0.1,.25,.5,1]:
        power[f'pzero_rate_{rate}']=np.exp(-power.total_size_factor*rate)
    write(power.reset_index(),RES/'illustrative_zero_count_power.tsv')


if __name__=='__main__':main()
