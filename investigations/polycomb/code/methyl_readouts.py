# investigations/polycomb/code/methyl_readouts.py
"""Marginal and conditional H3K27me3 and RNA responses in four balanced H3K27me1-by-H3K36me2 groups."""
import argparse

import numpy as np
import pandas as pd

from helpers import R,TAB,read,write
from k36split import rnamatrix
from me1_forecast import load_panel,panels
from me1_within import interaction
from methyl_groups import ARM
from side_evidence import chromosome_draws
from window_rna import LIBS
from window_rna_test import counts as window_rna,HELD
from within_mask import summarize

COMPARISONS={
    'K_at_lowM':[-1,1,0,0], 'K_at_highM':[0,0,-1,1],
    'M_at_lowK':[-1,0,1,0], 'M_at_highK':[0,-1,0,1],
    'difference_of_differences':[1,-1,-1,1],
    'lowM_highK_minus_highM_lowK':[0,1,-1,0],
    'high_both_minus_low_both':[-1,0,0,1],
    'K_average':[-.5,.5,-.5,.5], 'M_average':[-.5,-.5,.5,.5]
}
CONTRAST={k:v for k,v in zip(ARM,np.eye(4),strict=True)}|COMPARISONS


def data(d):
    for mode in ['map30','unique']:
        v,s=panels(d,mode)
        for k in ['early','adult']:
            assert s[k].condition.tolist()==['ctrl']*4+['mut']*4
            yield k,mode,'ratio',v[k],s[k]
            yield k,mode,'meanlog',np.log2(.25+v[k]),s[k]
    t,z,_,_=window_rna()
    ix=pd.Index(t.landmark).get_indexer(d.landmark)
    assert np.min(ix)>=0 and np.all(t.chrom.to_numpy()[ix]==d.chrom.to_numpy())
    meta=read(R/'investigations/rna/tables/public_rnaseq_biology.tsv').set_index('public_name').loc[LIBS].reset_index()
    s=meta.iloc[HELD].reset_index(drop=True)
    assert s.condition.tolist()==['ctrl']*4+['mut']*4
    s['collection']=s[['age_days','sex','birth_date','collection_date']].astype(str).agg('_'.join,axis=1)
    s['key']=s.public_name
    assert s.collection.to_list()[:4]==s.collection.to_list()[4:]
    local=z[ix][:,HELD]
    region=rnamatrix(d).reshape(len(d),14)[:,HELD]
    np.testing.assert_allclose((region[:,4:]-region[:,:4]).mean(axis=1),d.held_rna)
    yield 'rna_exact','held','ratio',local,s
    yield 'rna_exact','held','meanlog',np.log2(.25+local),s
    yield 'rna_25kb','held','meanlog',region,s


def readout(d,w,source,stamp,draw):
    profiles={};records=[];per_lib=[]
    mass=draw(w)
    assert np.min(mass)>0
    for outcome,mode,metric,y,s in source:
        h=w.T@y
        z=np.stack([draw(y*w[:,j,None])/mass[:,j,None] for j in range(4)],axis=1)
        assert np.isfinite(h).all() and np.isfinite(z).all()
        if metric=='ratio':
            assert np.min(h)>0 and np.min(z)>0
            h=np.log2(h);z=np.log2(z)
        for label,a in CONTRAST.items():
            v=np.asarray(a)@h
            boot=np.einsum('k,rkj->rj',a,z)
            fit=summarize(v,boot,s)
            fields=dict(**stamp,outcome=outcome,mode=mode,scale=metric,contrast=label)
            records.append({**fields,**fit[0]})
            if outcome in ['early','adult']:
                profiles[outcome,mode,metric,label]=fit
            if label in ARM:
                per_lib.append(pd.DataFrame(dict(sample=s.key,condition=s.condition,collection=s.collection,
                                  log_level=v)).assign(**fields))
        for main in ['K','M']:
            low=COMPARISONS[main+'_at_low'+('M' if main=='K' else 'K')]
            high=COMPARISONS[main+'_at_high'+('M' if main=='K' else 'K')]
            np.testing.assert_array_equal(np.subtract(high,low),COMPARISONS['difference_of_differences'])
    for (phase,mode,metric,label),value in profiles.items():
        if phase=='early':
            r=interaction(value,profiles['adult',mode,metric,label])
            records.append(dict(**stamp,outcome='adult_minus_early',mode=mode,scale=metric,contrast=label,**r))
    return records,per_lib


def events(d,definition,weights):
    # A single assignment supplies reproducible counts and denominators.
    # Weighted frequencies can use the same genomic position in different arms.
    r=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert len(r)==len(d) and r.new_site.sum()==54
    np.testing.assert_array_equal(d.relative_new,r.new_site)
    tbl=read(TAB/f'methyl_groups_{definition}_first_assignment.tsv.gz')
    rows=[]
    for choice in ['P63','P78']:
        z=tbl[tbl.assignment.eq(choice)].reset_index(drop=True)
        assert z.landmark.equals(d.landmark)
        draw=chromosome_draws(d.chrom.to_numpy())
        for mode in ['illustration','balanced']:
            if mode=='illustration':
                w=np.column_stack([z.group.eq(j).to_numpy() for j in range(4)]).astype(float)
                w=w/w.sum(axis=0)
            else:
                a=weights[(weights.method=='baseline')&(weights.nomination==choice)]
                if a.empty:
                    continue
                np.testing.assert_array_equal(a.landmark,d.landmark)
                w=a[ARM].to_numpy()
            denom=draw(w)
            for key in ['new_site','gain','loss','large_gain','large_loss']:
                v=r[key].to_numpy(dtype='f8')
                assert np.isin(v,[0.,1.]).all()
                p=w.T@v
                boot=draw(w*v[:,None])/denom
                for j,name in enumerate(ARM):
                    mask=w[:,j]>0
                    a,b=np.quantile(boot[:,j],[.025,.975])
                    rows.append(dict(assignment=choice,method=mode,group=name,event=key,n_positive=mask.sum(),
                           raw_events=int(v[mask].sum()),weighted_rate=p[j],chr_lo=a,chr_hi=b))
    return pd.DataFrame(rows)


def run(definition):
    d=load_panel()
    data_by_mark=list(data(d))
    weights=read(TAB/f'methyl_groups_{definition}_weights.tsv.gz')
    draw=chromosome_draws(d.chrom.to_numpy())
    results=[];libs=[]
    for (method,nomination),q in weights.groupby(['method','nomination']):
        np.testing.assert_array_equal(q.landmark,d.landmark)
        w=q[ARM].to_numpy()
        np.testing.assert_allclose(w.sum(axis=0),1.)
        assert np.min(w)>=0
        stamp=dict(method=method,nomination=nomination)
        records,samples=readout(d,w,data_by_mark,stamp,draw)
        results.extend(records);libs.extend(samples)
        print(definition,method,nomination,len(records),'effects',flush=True)
    df=pd.DataFrame(results)
    freq=events(d,definition,weights)
    f='methyl_groups_'+definition
    write(df,TAB/f'{f}_effects.tsv')
    write(pd.concat(libs,ignore_index=True),TAB/f'{f}_samples.tsv.gz')
    write(freq,TAB/f'{f}_events.tsv')
    show=df.query("method=='baseline' and nomination=='combined' and ((mode=='map30' and scale=='ratio') or (mode=='held' and scale=='meanlog'))")
    print(show.pivot(index='contrast',columns='outcome',values='estimate').round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('definition',choices=['median','zero'])
    run(p.parse_args().definition)

