# investigations/polycomb/code/methyl_disjoint_test.py
"""Independent starting levels, gene associations and spatial resolution of four-way contrasts."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from me1_forecast import load_panel
from methyl_disjoint import PROGRAMS,ARM,HALVES,OPPOSITE,roster_genes
from methyl_readouts import data,readout,CONTRAST
from me1_within import delta,interaction
from side_evidence import chromosome_draws
from side_inference import signals as flank_signals
from window_rna_test import counts as window_rna,HELD
from within_mask import summarize

MAIN=['K_average','M_average','high_both_minus_low_both','lowM_highK_minus_highM_lowK','difference_of_differences']


def setup(program,d):
    prefix='methyl_disjoint_'+program+'_'
    if len(read(TAB/(prefix+'unsupported.tsv')))==288:
        print('Entire design unsupported',program,flush=True)
        return None
    q=read(TAB/(prefix+'weights.tsv.gz'))
    a=read(TAB/(prefix+'assignments.tsv.gz'))
    unit=d
    values=list(data(d))
    info={}
    if program.startswith('control_'):
        which=OPPOSITE[program[-1]]
        v=[]
        for k,mode,scale,y,s in values:
            if k in ['early','adult']:
                idx=HALVES[which]
                y=y[:,idx];s=s.iloc[idx].reset_index(drop=True)
            v.append((k,mode,scale,y,s))
        values=v
    elif program=='genes':
        i,g,expression=roster_genes(d)
        unit=d.iloc[i].reset_index(drop=True)
        values=[(k,mode,scale,y[i],s) for k,mode,scale,y,s in values]
        sam=next(s for k,mode,scale,y,s in values if k=='rna_25kb')
        values.append(('gene_RNA','held','meanlog',expression[:,HELD],sam))
        info=g
    assert q.landmark.nunique()==len(unit)
    return prefix,q,a,unit,values,info


def check_signal(assign,split,label,arm,observed):
    key={'rna_25kb':'held_rna_broad','rna_exact':'held_rna_local','gene_RNA':'held_gene_RNA'}[label]
    a=assign if split<0 else assign[assign.split.eq(split)]
    value=a.loc[a.group.eq(arm),key].mean()
    np.testing.assert_allclose(value,observed,atol=1.e-8)


def pooled(q,assign,u,values,prefix):
    out=[];libraries=[];direct=[]
    draw=chromosome_draws(u.chrom.to_numpy())
    for split,t in q.groupby('split'):
        np.testing.assert_array_equal(t.landmark,u.landmark)
        w=t[ARM].to_numpy()
        np.testing.assert_allclose(w.sum(axis=0),1.)
        assert t.used.nunique()==1 and t.used.iat[0]*4==(len(assign) if split==-1 else assign.split.eq(split).sum())
        if split==-1:
            key=dict(split=split,assignments=t.used.iat[0])
            table,libs=readout(u,w,values,key,draw)
            out+=table;libraries+=libs
            check=pd.DataFrame(table)
        # Per-split estimates are checks on stability, not extra observations.
        for label,mode,metric,y,s in values:
            if mode=='unique':
                continue
            v=w.T@y
            if metric=='ratio':
                assert v.min()>0
                v=np.log2(v)
            z=delta(v)
            for name,coef in CONTRAST.items():
                effect=coef@z
                if label in ['rna_25kb','rna_exact','gene_RNA'] and metric=='meanlog' and name in ARM:
                    check_signal(assign,split,label,name,effect)
                if split==-1:
                    old=check[(check.outcome==label)&(check['mode']==mode)&(check.scale==metric)&(check.contrast==name)]
                    np.testing.assert_allclose(effect,old.estimate.item(),atol=1.e-8)
                direct.append(dict(split=split,n_folds=t.used.iat[0],outcome=label,scale=metric,
                      contrast=name,estimate=effect))
    write(pd.DataFrame(out),TAB/(prefix+'effects.tsv'))
    write(pd.concat(libraries,ignore_index=True),TAB/(prefix+'samples.tsv.gz'))
    z=pd.DataFrame(direct)
    write(z,TAB/(prefix+'rotation.tsv.gz'))
    print(z.query("split==-1 and scale=='meanlog'").pivot(index='contrast',columns='outcome',values='estimate').round(4).to_string())


def neighborhood(d,values):
    z=read(TAB/'side_measures.tsv.gz')
    ids=pd.Index(d.landmark).get_indexer(z.landmark)
    assert ids.min()>=0 and len(z)==4437
    np.testing.assert_array_equal(z.chrom,d.chrom.to_numpy()[ids])
    mode,keys,x,pseudo=next(flank_signals('raw',z))
    assert mode=='map30' and pseudo==.25
    _,_,sites,rna=window_rna()
    assert sites.landmark.equals(z.landmark)
    source={}
    meta={}
    for lab,theme,scale,y,s in values:
        if scale!='ratio' or theme=='unique':
            continue
        assert lab in ['early','adult','rna_exact']
        source[lab,'local']=y[ids]
        meta[lab]=s
    assert keys==meta['early'].key.to_list()+meta['adult'].key.to_list()
    for name,size in [('inner',2000),('near',8000),('outer',40000)]:
        # Before adding any pseudocount express each neighboring interval at
        # the same 4,001 bp exposure as the central window.
        both=(x[name,'left']+x[name,'right'])*.5*(4001./size)
        source['early',name]=both[:,:8]
        source['adult',name]=both[:,8:]
        source['rna_exact',name]=rna[name][:,:,HELD].mean(axis=1)*(4001./size)
    return ids,z,source,meta


def spatial(d,weights,values,prefix):
    ids,z,data,meta=neighborhood(d,values)
    w0=weights[weights.split.eq(-1)].reset_index(drop=True)
    np.testing.assert_array_equal(w0.landmark,d.landmark)
    w=w0.loc[ids,ARM].to_numpy()
    support=w.sum(axis=0)
    w=w/support
    np.testing.assert_allclose(w.sum(axis=0),1.,atol=1.e-8)
    draw=chromosome_draws(z.chrom.to_numpy())
    denominator=draw(w)
    out=[];samp=[]
    means=[]
    for metric in ['ratio','meanlog']:
        for age,s in meta.items():
            by_area={}
            for name in ['local','inner','near','outer']:
                y=data[age,name]
                if metric=='meanlog':
                    y=np.log2(y+.25)
                high=w.T@y
                boot=np.stack([draw(y*w[:,j,None])/denominator[:,j,None] for j in range(4)],axis=1)
                if metric=='ratio':
                    assert min(high.min(),boot.min())>0
                    high=np.log2(high);boot=np.log2(boot)
                by_area[name]=(high,boot)
                for j,arm in enumerate(ARM):
                    means.append(pd.DataFrame(dict(sample=s.key,collection=s.collection,
                                    condition=s.condition,log_signal=high[j])).assign(arm=arm,retained=support[j],
                                    mode=metric,outcome=age,area=name))
            for name in ['inner','near','outer']:
                by_area['local_minus_'+name]=tuple(a-b for a,b in zip(by_area['local'],by_area[name],strict=True))
            for region,(high,boot) in by_area.items():
                for name in MAIN:
                    a=CONTRAST[name]
                    record=summarize(a@high,np.einsum('k,rkj->rj',a,boot),s)
                    out.append(dict(mode=metric,outcome=age,area=region,contrast=name,**record[0]))
    write(pd.DataFrame(out),TAB/(prefix+'spatial.tsv'))
    write(pd.concat(means,ignore_index=True),TAB/(prefix+'spatial_samples.tsv.gz'))
    print('Matched spatial subset',len(ids),'retained weight',support.round(4))


def run(program):
    d=load_panel()
    result=setup(program,d)
    if result is None:
        return
    prefix,q,a,u,values,metadata=result
    pooled(q,a,u,values,prefix)
    if program in ['main','direct']:
        spatial(d,q,values,prefix)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('program',choices=PROGRAMS)
    run(p.parse_args().program)

