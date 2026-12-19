# investigations/polycomb/code/gene_marker_compare.py
"""Are ACTIVITY-associated marks affected differently at the same transcription start versus interior?"""
import numpy as np
import pandas as pd

from helpers import TAB, read, write
from side_evidence import chromosome_draws, population_contrast, welch4

MODES=['map30','unique','mono']
POSITIONS=['tss','local','interior']


def opt(selector,marker,metadata):
    if selector=='seven':
        return np.ones(len(metadata),dtype=bool)
    if marker=='k4':
        if selector=='recent_k4':
            return metadata.age.eq('P60').to_numpy()
        return ~((metadata.condition=='ctrl')&(metadata.rep==1)).to_numpy()
    assert marker=='ac'
    if selector=='age_matched_ac':
        return metadata.rep.le(3).to_numpy()
    return np.ones(len(metadata),dtype=bool)


def inputs(label,w,ids,draw):
    profile=read(TAB/f'gene_fragment_{label}_samples.tsv')
    data=read(TAB/f'gene_fragment_{label}_counts.tsv.gz')
    depth=read(TAB/f'gene_fragment_{label}_depth.tsv')
    reported=read(TAB/f'gene_fragment_{label}_effects.tsv')
    meta=profile[profile['mode'].eq('map30')&profile.area.eq('local')].reset_index(drop=True)
    assert meta.key.equals(depth.key)
    if label=='k4':
        assert meta.condition.tolist()==['ctrl']*4+['mut']*3
        assert meta.age.tolist()==['P68','P50','P60','P60','P50','P60','P60']
    else:
        assert meta.condition.tolist()==['ctrl']*5+['mut']*5
    h,l=w.high.to_numpy(),w.low.to_numpy()
    table={}
    for mode in MODES:
        for location in POSITIONS:
            subset=profile[profile['mode'].eq(mode)&profile.area.eq(location)].reset_index(drop=True)
            assert subset.key.equals(meta.key)
            u=data[data['mode'].eq(mode)&data.area.eq(location)].set_index('ensembl').loc[ids]
            counts=u[meta.key].to_numpy(dtype=float)
            signal=counts*4001/u.bp.to_numpy()[:,None]*1.e6/depth[mode].to_numpy()[None,:]
            obs,boot=population_contrast(signal,h,l,draw,'ratio')
            np.testing.assert_allclose(obs,subset.contrast,atol=1.e-8)
            np.testing.assert_allclose(h@signal,subset.high,atol=1.e-8)
            np.testing.assert_allclose(l@signal,subset.low,atol=1.e-8)
            named=reported[reported['mode'].eq(mode)&reported.area.eq(location)&reported['pop'].eq('nominal')].iloc[0]
            chosen=opt('nominal',label,meta)
            first,second=np.split(obs[chosen],2)
            np.testing.assert_allclose(named.estimate,second.mean()-first.mean(),atol=1e-8)
            table[mode,location]=dict(value=obs,sample=boot,upper=h@signal,lower=l@signal)
        for location in ['interior','local']:
            table[mode,'tss_minus_'+location]={k:table[mode,'tss'][k]-table[mode,location][k] for k in ['value','sample']}
    return meta,table


def report():
    w=read(TAB/'gene_cross_weights.tsv.gz').query("scheme=='projection'")
    anchors=read(TAB/'gene_location_sites.tsv.gz').set_index('landmark').loc[w.landmark]
    assert len(anchors)==701 and anchors.ensembl.is_unique
    draw=chromosome_draws(anchors.chrom.to_numpy())
    meta={};signals={}
    for tag in ['ac','k4']:
        meta[tag],signals[tag]=inputs(tag,w,anchors.ensembl,draw)
    def strata(s):
        return set(zip(s.sex,s.age,s.collection_date,strict=True))
    assert strata(meta['ac']).isdisjoint(strata(meta['k4']))
    rows=[];details=[]
    for spec in ['nominal','seven','recent_k4','age_matched_ac']:
        for mode,pos in signals['k4']:
            groups=[];diff=[];unc=[]
            sizes=[]
            for mark in ['k4','ac']:
                x=meta[mark]
                use=opt(spec,mark,x)
                q=signals[mark][mode,pos]
                b=use&x.condition.eq('ctrl').to_numpy()
                t=use&x.condition.eq('mut').to_numpy()
                if spec!='seven':
                    assert b.sum()==t.sum()
                    assert np.array_equal(x.collection_date[b],x.collection_date[t])
                    assert np.array_equal(x.sex[b],x.sex[t])
                c=q['value'][b];m=q['value'][t]
                sizes.extend([len(c),len(m)])
                if spec=='seven':
                    groups.extend([m,c])
                else:
                    groups.append(m-c)
                diff.append(m.mean()-c.mean())
                unc.append(q['sample'][:,t].mean(axis=1)-q['sample'][:,b].mean(axis=1))
                if pos in POSITIONS:
                    info=dict(spec=spec,mode=mode,area=pos,mark=mark)
                    for opt_group,flag in [('ctrl',b),('mut',t)]:
                        u=q['upper'][flag]
                        l=q['lower'][flag]
                        details.append(dict(**info,condition=opt_group,n=len(u),upper=u.mean(),lower=l.mean(),
                            mean_ratio=np.log2(u/l).mean(),ids=','.join(x.key[flag])))
            signs=[1,-1,-1,1] if spec=='seven' else [1,-1]
            a,b=welch4(groups,signs)
            low,high=np.quantile(unc[0]-unc[1],[.025,.975])
            rows.append(dict(spec=spec,mode=mode,area=pos,k4_ctrl=sizes[0],k4_mut=sizes[1],ac_ctrl=sizes[2],ac_mut=sizes[3],
                       k4=diff[0],ac=diff[1],effect=diff[0]-diff[1],low=a,high=b,chr_low=low,chr_high=high))
    result=pd.DataFrame(rows)
    print(result[result['mode'].eq('map30')].round(4).to_string(index=False))
    write(result,TAB/'gene_activity_comparison.tsv')
    write(pd.DataFrame(details),TAB/'gene_activity_arms.tsv')


if __name__=='__main__':
    report()
