# investigations/polycomb/code/conway_arm_response.py
"""Separate gains from losses in each arm of the matched mESC comparison.

Each genotype difference in the log ratio can also be calculated as the
difference between the two groups' log responses. Their signs can depend
on the global calibration even when the contrast is exactly invariant.
"""
import argparse

import numpy as np
import pandas as pd

from conway_matrix import Panel,CONTRASTS,delete_bounds
from helpers import TAB,read,write
from side_evidence import chromosome_draws

NAMES=['higher','lower']


def mean_and_omissions(y,w,chrom):
    m=w.T@y
    estimates=[]
    for j in range(2):
        z=w[:,j]
        present=np.bincount(chrom,weights=z)
        assert present.max()<.85
        totals=np.zeros((len(present),y.shape[1]))
        np.add.at(totals,chrom,z[:,None]*y)
        estimates.append((m[j]-totals)/(1.-present[:,None]))
    all_values=np.concatenate([m[:,None,:],np.stack(estimates)],axis=1)
    assert np.isfinite(all_values).all() and all_values.min()>0
    return all_values


def outcome(panel,x):
    # Rows index both K36me2 groups and the full or chromosome-omitted
    # windows in each group. Columns index the physical ChIP and input runs.
    for mark in ['tri','ub','input','ac','di']:
        series={}
        for name,(a,b) in CONTRASTS.items():
            if not panel.available(a,mark) or not panel.available(b,mark):
                continue
            ctrl=panel.names(a,mark).index.to_numpy()
            perturbed=panel.names(b,mark).index.to_numpy()
            assert len(ctrl)==len(perturbed)
            change=x[:,:,perturbed]-x[:,:,ctrl]
            if len(ctrl)>1:
                for j in range(len(ctrl)):
                    series[name+'_'+str(j+1)]=change[:,:,j]
            series[name]=change.mean(axis=2)
        for label,left,right,l,m in [
             ('E14','clone1','clone2',.5,.5),('AJ_minus_E14','AJ','E14',1.,-1.),
             ('AJ_minus_EV','AJ','EV',1.,-1.),('PCL_minus_TCF','PCL','TCF',1.,-1.),
             ('AJ_vs_PCL','AJ_minus_E14','PCL_minus_TCF',1.,-1.),
             ('rescue_minus_EV','rescue','EV',1.,-1.)]:
            if left in series and right in series:
                series[label]=series[left]*l+series[right]*m
        for term,v in series.items():
            yield mark,term,v


def averages(panel,expected,w,stamp):
    use=w.sum(axis=1)>0
    labels,chrom=np.unique(panel.d.chrom.to_numpy()[use],return_inverse=True)
    # Same order of chromosome deletions as in the main test.
    assert len(labels)>=5
    estimated=mean_and_omissions(panel.raw[use],w[use],chrom)
    rows=[];libraries=[]
    saved={}
    for scale in ['cpm','dm','rx']:
        factors=panel.meta[scale+'_factor'].to_numpy()
        y=np.log2(estimated*factors[None,None,:])
        assert np.isfinite(y).all()
        for j,m in panel.meta.iterrows():
            libraries.append(dict(**stamp,scale=scale,gsm=m.gsm,cell=m.cell,mark=m.mark,rep=m.rep,
                high_log2=y[0,0,j],low_log2=y[1,0,j],difference=y[0,0,j]-y[1,0,j]))
        for mark,name,values in outcome(panel,y):
            reference=expected.loc[(mark,name),:]
            z=values[0]-values[1]
            lo,hi=delete_bounds(z[0],z[1:])
            np.testing.assert_allclose([z[0],lo,hi],[reference.estimate,reference.chr_low,reference.chr_high],atol=1.e-7)
            if scale=='cpm':
                saved[mark,name]=z
            else:
                np.testing.assert_allclose(z,saved[mark,name],atol=1.e-8)
            for j,arm in enumerate(NAMES):
                val=values[j]
                a,b=delete_bounds(val[0],val[1:])
                rows.append(dict(**stamp,scale=scale,mark=mark,contrast=name,group=arm,
                    estimate=val[0],chr_low=a,chr_high=b,n_chrom=len(labels),
                    n_in_group=int((w[:,j]>0).sum()),effective=1./(w[:,j]@w[:,j]),
                    high_minus_low=z[0],diff_chr_low=lo,diff_chr_high=hi))
    assert len(saved)==len(expected)
    return rows,libraries


def cases(panel,weights,stamp):
    draw=chromosome_draws(panel.d.chrom.to_numpy())
    den=draw(weights)
    assert den.min()>0
    high=weights[:,0]>0
    low=weights[:,1]>0
    for name,(a,b) in CONTRASTS.items():
        if not (panel.available(a,'tri') and panel.available(b,'tri')):
            continue
        pairs=panel.counts(a,'tri')+panel.counts(b,'tri')
        total=pairs.sum(axis=1)
        useful=(pairs>0).all(axis=1)
        for scale in ['cpm','rx']:
            y=panel.change(name,'tri',scale=scale,pseudo=.5)
            assert y.shape==pairs.shape
            score=y.mean(axis=1)
            labels={'gain':(score>0)&useful,'loss':(score<0)&useful,
              'tie':(score==0)&useful,'missing_pair':~useful,'below_ten_reads':total<10,
              'gain_all':(y>0).all(axis=1)&useful,'loss_all':(y<0).all(axis=1)&useful,
              'large_gain':(score>1.)&useful,'large_loss':(score< -1.)&useful}
            assert np.all(np.stack([labels[k] for k in ['gain','loss','tie','missing_pair']]).sum(axis=0)==1)
            for label,flag in labels.items():
                freq=weights.T@flag
                boots=draw(weights*flag[:,None])/den
                delta=boots[:,0]-boots[:,1]
                dif_lo,dif_hi=np.quantile(delta,[.025,.975])
                ok=(boots>0).all(axis=1)
                rr_lo,rr_hi=(np.quantile(boots[ok,0]/boots[ok,1],[.025,.975]) if ok.mean()>=.975 else (np.nan,np.nan))
                yield dict(**stamp,contrast=name,scale=scale,measure=label,n_reps=y.shape[1],
                    n_high=high.sum(),n_low=low.sum(),overlap=(high&low).sum(),
                    count_high=(high&flag).sum(),count_low=(low&flag).sum(),rate_high=freq[0],rate_low=freq[1],
                    diff=freq[0]-freq[1],chr_low=dif_lo,chr_high=dif_hi,
                    ratio=freq[0]/freq[1] if freq[1]>0 else np.nan,ratio_low=rr_lo,ratio_high=rr_hi,
                    positive_draws=ok.sum(),total_draws=len(ok))


def run(phase):
    p=Panel(phase,50)
    sites=read(TAB/f'conway_{phase}_50_all_sites.tsv.gz')
    effects=read(TAB/f'conway_{phase}_50_all_effects.tsv.gz')
    details=[];rates=[];lib=[]
    for (selection,model),t in sites.groupby(['selection','model']):
        if set(t.split)!={1,2}:
            print('Incomplete assignment',selection,model,flush=True)
            continue
        stamp=dict(selection=selection,model=model)
        w=np.zeros((len(p.d),2))
        for _,g in t.groupby('split'):
            assert g.row.is_unique and g.row.between(0,len(w)-1).all()
            matrix=g[['high','low']].to_numpy()
            assert np.all(np.logical_xor(matrix[:,0]>0,matrix[:,1]>0))
            np.testing.assert_allclose(matrix.sum(axis=0),1.)
            w[g.row.to_numpy()]+=matrix/2.
        ref=effects[(effects.selection==selection)&(effects.model==model)&(effects.population=='all')&
                    (effects['summary']=='ratio')].set_index(['mark','contrast'],verify_integrity=True)
        if not len(ref):
            print('No original comparison',selection,model,flush=True)
            continue
        a,b=averages(p,ref,w,stamp)
        details.extend(a);lib.extend(b)
        rates.extend(cases(p,w,stamp))
        print(selection,model,'checked',len(a),'group effects',flush=True)
    z=pd.DataFrame(details)
    write(z,TAB/f'conway_{phase}_group_effects.tsv')
    write(pd.DataFrame(lib),TAB/f'conway_{phase}_group_libraries.tsv.gz')
    write(pd.DataFrame(rates),TAB/f'conway_{phase}_group_events.tsv')
    print(z[(z.selection=='active_upper')&(z.model=='local')&(z.mark=='tri')&
            z.contrast.isin(['EV','rescue','AJ','TCF','PCL','E14'])].pivot(
            index=['contrast','group'],columns='scale',values='estimate').round(4).to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=['first','rescue','all'])
    run(parser.parse_args().phase)
