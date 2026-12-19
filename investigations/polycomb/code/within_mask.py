# investigations/polycomb/code/within_mask.py
"""Map the paired-reference H3K27me3 sample to fixed coding-gene and H3K27me1 units."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from helpers import AUTO,COLUMNS,LENGTHS,TAB,hash_file,read,write
from mask_quantify import PANEL,SCOPES,LABELS,MODES,position,source
from mask_effects import matrix
from me1_within import design,delta,uncertainty,interaction
from side_evidence import chromosome_draws,population_contrast,welch4
from within_influence import assignments


def make_regions():
    b=read(TAB/'me1_blocks_positions.tsv.gz')
    g=read(TAB/'coding_methyl_forms.tsv.gz')
    r=read(TAB/'marker_recovered.tsv.gz')
    parts=read(TAB/'me1_blocks_parts.tsv.gz')
    genome=read(TAB/'coding_segments.tsv.gz')
    c=genome[genome.scope.eq('coding')&genome.id.isin(g.id)].copy()
    mask=read(TAB/'mask_windows.tsv.gz')
    m=mask[mask.panel.eq('summit')].reset_index(drop=True)
    assert len(m)==5037 and m.key.is_unique
    assert b.block.is_unique and g.id.is_unique and r.id.is_unique
    units=[];regions=[]
    count=0
    for panel,unit,fragments,key in [('block',b,parts,'block'),('gene',g,c,'id'),('reference',r,r,'id'),('check',m,m,'key')]:
        j=pd.Index(unit[key]).get_indexer(fragments[key])
        assert j.min()>=0 and np.unique(j).size==len(unit)
        start=fragments.start.to_numpy();end=fragments.end.to_numpy()
        size=np.bincount(j,weights=end-start)
        expected={'block':'bp','gene':'retained_bp','reference':'gene_bp','check':'bp'}[panel]
        np.testing.assert_array_equal(size,unit[expected])
        np.testing.assert_array_equal(unit.chrom.to_numpy()[j],fragments.chrom)
        units.append(pd.DataFrame(dict(panel=panel,chrom=unit.chrom,key=unit[key].astype(str),bp=size.astype('i8'))))
        regions.append(fragments[COLUMNS].assign(row=j+count))
        count+=len(unit)
    return pd.concat(units,ignore_index=True),pd.concat(regions,ignore_index=True),b,g,r


def measured(table,units,regions,method):
    a=position(table,method)
    eligible=a[a.outcome.eq(5)]
    indices=eligible.groupby('ch').indices
    values=np.zeros(len(regions),dtype='i8')
    checked=0
    for c,idx in regions.groupby('chrom').indices.items():
        x=eligible.iloc[indices[int(c[3:])]].mid.to_numpy()
        assert x.min()>=0 and x.max()<LENGTHS[c]
        ordered=np.sort(x)
        start=regions.start.to_numpy()[idx];stop=regions.end.to_numpy()[idx]
        y=np.searchsorted(ordered,stop)-np.searchsorted(ordered,start)
        values[idx]=y
        for j in np.linspace(0,len(idx)-1,5,dtype=int):
            assert y[j]==((x>=start[j])&(x<stop[j])).sum()
            checked+=1
    count=np.bincount(regions.row,weights=values,minlength=len(units)).astype('i8')
    assert count.sum()==values.sum() and min(count)>=0
    for category in ['block','gene','reference']:
        assert 0<count[units.panel.eq(category)].sum()<=len(eligible)
    return len(eligible),count,checked


def quantify(scope):
    samples,old=matrix(scope)
    meta=read(PANEL).set_index('run_accession').loc[samples.run].reset_index()
    assert samples.run.equals(meta.run_accession)
    u=read(TAB/'mask_units.tsv.gz')
    units,regions,b,g,r=make_regions()
    checks=units.panel.eq('check')
    index=u[u.panel.eq('summit')].set_index('key',verify_integrity=True).loc[units.loc[checks,'key']]
    lookup=u.reset_index().query("panel=='summit'").set_index('key').loc[units.loc[checks,'key'],'index'].to_numpy()
    assert np.array_equal(index.chrom,units.loc[checks,'chrom'])
    records=[];saved={}
    for i,lib in enumerate(meta.itertuples(index=False)):
        path,proof=source(lib)
        t=pd.read_parquet(path,use_threads=False)
        assert len(t)==proof['posttrim']
        for method in LABELS:
            depth,values,n=measured(t,units,regions,method)
            assert depth==proof[method+'_high']==samples.at[i,method]
            np.testing.assert_array_equal(old[lookup,MODES.index(method),i],values[checks])
            records.append(dict(key=lib.run_accession,stage=lib.stage,condition=lib.condition,
                rep=lib.rep,hash=hash_file(path),method=method,depth=depth,validation=len(lookup),checks=n))
            saved[lib.run_accession+'_'+method]=values
        print('verified',lib.run_accession,lib.label,records[-2]['depth'],records[-1]['depth'],flush=True)
    q=pd.concat([units,pd.DataFrame(saved)],axis=1)
    write(pd.DataFrame(records),TAB/f'within_mask_{scope}_checks.tsv')
    write(q[~checks],TAB/f'within_mask_{scope}_counts.tsv.gz')
    return q,b,g,r,meta


def panels(b,g,r):
    w=assignments(b)
    yield 'k36','block',b.chrom.to_numpy(),w
    select=read(TAB/'me1_within_initial_weights.tsv.gz')
    z=select.query("mode=='map30' and area=='internal' and match=='position'")
    assert set(z.nomination)=={'A','B'}
    me1=np.zeros_like(w)
    for k,col in enumerate(['high','low']):
        j=pd.Index(b.block).get_indexer(z[col])
        assert np.min(j)>=0
        np.add.at(me1[:,k],j,z.weight.to_numpy()/2.)
    yield 'me1','block',b.chrom.to_numpy(),me1
    long=g.gene_bp.ge(100000)&g.expressed
    low,high=np.quantile(g.loc[long,'me1'],[.25,.75])
    h=long&g.me1.ge(high);l=long&g.me1.le(low)
    assert h.sum()==l.sum()==368
    yield 'gene_me1','gene',g.chrom.to_numpy(),np.column_stack([h/h.sum(),l/l.sum()])
    h=r['class'].eq('gain');l=r['class'].eq('other')
    assert h.sum()==441 and l.sum()==18853
    yield 'gain_ref','reference',r.chrom.to_numpy(),np.column_stack([h/h.sum(),l/l.sum()])


def summarize(v,boot,s):
    result=design(s)(v)
    c,m=np.split(v,2)
    e=result['estimate'];half=uncertainty(result)
    lo,hi=welch4([c,m],[-1,1])
    draw=delta(boot)
    info=dict(**result,low=e-half,high=e+half,chr_low=np.quantile(draw,.025),chr_high=np.quantile(draw,.975),
              unpaired_low=lo,unpaired_high=hi,first=c.mean(),second=m.mean())
    return info,draw,v,[c,m]


def run(scope):
    q,b,g,r,s=quantify(scope)
    results=[];samples=[]
    for model,panel,chrom,w in panels(b,g,r):
        x=q[q.panel.eq(panel)].reset_index(drop=True)
        assert np.array_equal(x.chrom,chrom)
        np.testing.assert_allclose(w.sum(axis=0),[1.,1.])
        fn=chromosome_draws(chrom)
        trajectories={}
        for k in ['P12','adult']:
            m=s[s.stage.eq(k)].reset_index(drop=True)
            if len(m)==0:
                assert k=='P12' and scope=='adult'
                continue
            assert m.condition.tolist()==['ctrl']*4+['mut']*4
            contrast={}
            signal={}
            for method in LABELS:
                y=x[m.run_accession+'_'+method].to_numpy(dtype='f8')*1000./x.bp.to_numpy()[:,None]
                contrast[method]=population_contrast(y,*w.T,fn,'ratio')
                signal[method]=w.T@y
            contrast['full_minus_hard']=tuple(a-b for a,b in zip(contrast['full'],contrast['hard'],strict=True))
            for method,(v,boot) in contrast.items():
                tag=dict(test=model,method=method,age=k)
                stat=summarize(v,boot,m)
                trajectories[method,k]=stat
                results.append(dict(**tag,**stat[0]))
                for j,record in m.iterrows():
                    values=signal[method][:,j] if method in signal else [np.nan,np.nan]
                    samples.append(dict(**tag,key=record.run_accession,condition=record.condition,rep=record.rep,
                                     high_per_kb=values[0],low_per_kb=values[1],log_ratio=v[j]))
        if scope=='all':
            for name in contrast:
                result=interaction(trajectories[name,'P12'],trajectories[name,'adult'])
                results.append(dict(test=model,method=name,age='adult_minus_early',**result))
    out=pd.DataFrame(results)
    print(out[['test','method','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))
    write(out,TAB/f'within_mask_{scope}_effects.tsv')
    write(pd.DataFrame(samples),TAB/f'within_mask_{scope}_samples.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scope',choices=['adult','all'])
    run(p.parse_args().scope)

