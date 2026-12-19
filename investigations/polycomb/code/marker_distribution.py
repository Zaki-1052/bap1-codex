# investigations/polycomb/code/marker_distribution.py
"""Explain the signal difference between the full and interior-eligible H3K27me1 sets."""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from helpers import TAB,read,write
from marker_part_tests import AREAS,signals,chromosome_draws
from marker_parts import PARTS,STRATA
from mask_intervals import Hidden,get_mask


def visibility(d):
    w=read(TAB/'marker_parts.tsv.gz')
    mask=get_mask()
    n=np.zeros(len(w),dtype='i8')
    for c,t in w.groupby('chrom').indices.items():
        n[t]=Hidden(mask[c]).covered(w.start.to_numpy()[t],w.end.to_numpy()[t])
    z=w.assign(invisible=n).pivot_table(index='id',columns='area',values='invisible',aggfunc='sum',fill_value=0)
    z=z.loc[d.id]
    np.testing.assert_allclose(z.sum(axis=1).to_numpy(),d.gene_bp*d.hidden,atol=1.e-6)
    out=d[['id','chrom','M25_gene','class','gene_bp','eligible','both_unique','hidden']].copy()
    for key in PARTS:
        numerator=z[key].to_numpy()
        denom=d[key+'_bp'].to_numpy()
        assert (numerator<=denom).all()
        out[key+'_bp']=denom
        out[key+'_hidden']=np.divide(numerator,denom,out=np.full(len(d),np.nan),where=denom>0)
    return out


def populations(d):
    yield 'all',np.ones(len(d),bool)
    yield 'missing',~d.eligible.to_numpy()
    yield 'eligible',d.eligible.to_numpy()
    yield 'less_hidden',d.eligible.to_numpy()&d.interior_hidden.le(.50).to_numpy()&d.promoter_hidden.le(.50).to_numpy()
    yield 'coding',d.eligible.to_numpy()&d.both_unique.to_numpy()


def contrast(y,mask,draw):
    a=y[mask];b=y[~mask]
    first=a.mean();other=b.mean()
    def distribution(x,g):
        numerator=draw((g*x)[:,None])
        denominator=draw(g[:,None].astype('f8'))
        assert (denominator>0.).all()
        return numerator[:,0]/denominator[:,0]
    h=distribution(y,mask);l=distribution(y,~mask)
    assert (h>0).all() and (l>0).all()
    lo,hi=np.quantile(np.log2(h/l),[.025,.975])
    return dict(first=first,other=other,ratio=np.log2(first/other),lo=lo,hi=hi)


def summarize(d,y,group):
    n=max(1,int(np.ceil(len(y)*.05)))
    plot=np.quantile(y,[.10,.25,.5,.75,.90,.95,.99])
    upper=np.sort(y)[-n:]
    hidden=d.hidden if group=='whole' else d[group+'_hidden']
    bp=d.gene_bp if group=='whole' else d[group+'_bp']
    return dict(n=len(y),zero=(y==0).sum(),mean=y.mean(),p10=plot[0],p25=plot[1],
                median=plot[2],p75=plot[3],p90=plot[4],p95=plot[5],p99=plot[6],largest=y.max(),
                n_top=n,fraction_top=upper.sum()/y.sum(),mean_log=np.log2(.025+y).mean(),
                mean_hidden=hidden.mean(),median_bp=np.median(bp))


def run(stage):
    d=read(TAB/'marker_parts_sites.tsv.gz')
    q=visibility(d)
    names=['me1','adult','ac','k4']+(['ub'] if stage=='all' else [])
    details=[];ratios=[];rank=[];decompose=[]
    check=read(TAB/f'marker_checked_{stage}_means.tsv')
    for lab in names:
        mode,s,data=next(signals(lab,d))
        assert mode=='map30'
        for gt in STRATA:
            keep=s.condition.eq(gt).to_numpy()
            y={k:v[:,keep].mean(axis=1) for k,v in data.items()}
            whole=y['whole']
            base=lab+'_'+gt+'_'
            q[base+'whole']=whole
            q[base+'rank']=100.*(rankdata(whole)-.5)/len(q)
            for key in ['promoter','interior']:
                q[base+key]=np.where(q[key+'_bp'].gt(0),y[key],np.nan)
            if lab!='k4':
                test=check[(check['first']=='gain')&(check.other=='other')&(check.population=='all')&
                           (check.method=='raw')&(check.field==base+'density')]
                np.testing.assert_allclose([whole[d['class']=='gain'].mean(),whole[d['class']=='other'].mean()],
                               [test.first_mean.item(),test.other_mean.item()],atol=1.e-9)
            for label in ['gain','loss','other']:
                p=d['class'].eq(label).to_numpy()
                status=d.eligible.to_numpy()
                full=whole[p].mean();part=whole[p&status].mean();missing=whole[p&~status].mean()
                fraction=status[p].mean()
                np.testing.assert_allclose(full,fraction*part+(1.-fraction)*missing)
                decompose.append(dict(mark=lab,gt=gt,tail=label,n=p.sum(),eligible=np.sum(p&status),
                    full=full,restricted=part,omitted=missing,fraction_omitted=(1-fraction)*missing/full,
                    rank_all=q.loc[p,base+'rank'].mean(),rank_eligible=q.loc[p&status,base+'rank'].mean(),
                    rank_omitted=q.loc[p&~status,base+'rank'].mean()))
            for label,flag in populations(q):
                areas=['whole'] if label in ['all','missing'] else AREAS
                for area in areas:
                    x=y[area]
                    cap=np.quantile(x[flag],.95)
                    assert cap>0
                    tag=dict(mark=lab,condition=gt,population=label,area=area)
                    for tail in ['gain','loss','other']:
                        m=flag&d['class'].eq(tail).to_numpy()
                        details.append(dict(**tag,tail=tail,**summarize(q[m],x[m],area)))
                    for tail in ['gain','loss']:
                        mask=flag&d['class'].isin([tail,'other']).to_numpy()
                        v=x[mask]
                        first=d.loc[mask,'class'].eq(tail).to_numpy()
                        draw=chromosome_draws(q.chrom.to_numpy()[mask])
                        for method,z in [('density',v),('capped',np.minimum(v,cap))]:
                            ratios.append(dict(**tag,tail=tail,n_first=first.sum(),n_other=(~first).sum(),
                                      method=method,cap95=cap,**contrast(z,first,draw)))
    # Compact summaries on the three actual illustrations use the same feature
    # definitions as the full distributions.
    chosen=q[q.M25_gene.isin(['Reck','Plxnb1','Elovl2'])]
    assert len(chosen)==3 and chosen['class'].eq('gain').all()
    prefix='marker_mass_'+stage+'_'
    for key,table in [('levels',pd.DataFrame(details)),('contrasts',pd.DataFrame(ratios)),
                    ('membership',pd.DataFrame(decompose)),('examples',chosen),('sites',q)]:
        write(table,TAB/(prefix+key+('.tsv.gz' if key=='sites' else '.tsv')))
    print(pd.DataFrame(decompose).query("gt=='mut'").round(4).to_string(index=False))
    print(pd.DataFrame(ratios).query("condition=='mut' and tail=='gain' and method=='density' and area=='interior'").round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['initial','all'])
    run(a.parse_args().stage)

