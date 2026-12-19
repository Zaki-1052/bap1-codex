# investigations/polycomb/code/cross_outcomes.py
"""Difference of K36-selected shifts between H2AK119ub response classes on the same samples."""
import argparse
import numpy as np
import pandas as pd

from age_interaction import estimate, ordered_tracks
from anchors import fetch, read_panel
from cross_groups import LABELS
from fragment_quant import matrix
from helpers import TAB,read,write
from side_evidence import chromosome_draws
from side_inference import intervals

ORDER=['lowU_lowK','lowU_highK','highU_lowK','highU_highK']


def data(label,d):
    source=LABELS[label]
    x=read_panel(source,'local','all').set_index('landmark').loc[d.landmark]
    assert np.array_equal(x.chrom,d.chrom) and np.array_equal(x.center,d.center)
    keys=ordered_tracks('P12')+ordered_tracks('adult')
    track=fetch(source,'local',columns=['row',*keys]).set_index('row').loc[x.row]
    values=track[keys].to_numpy(dtype='f8')
    check=np.log2(1+values[:,8:])
    np.testing.assert_allclose(check[:,4:].mean(axis=1)-check[:,:4].mean(axis=1),x.me3_d,atol=1e-6)
    yield 'plot',keys,{'ratio':values,'meanlog':np.log2(1+values)}
    if source!='ub':
        return
    for mode in ['map30','unique']:
        counts=[]
        samples=[]
        reference=[]
        for age in ['early','adult']:
            info,y=matrix(age,mode=mode)
            info=info.sort_values(['condition','rep']).reset_index(drop=True)
            assert info.condition.tolist()==['ctrl']*4+['mut']*4
            z=y.loc[d.landmark,info.key].to_numpy(dtype='f8')
            table=read(TAB/f'raw_{age}_normalization.tsv')
            norm=table[table['mode'].eq(mode)].set_index('key').loc[info.key]
            np.testing.assert_allclose(info.depth,norm.depth)
            samples+=info.key.to_list()
            counts.append(z*1.e6/info.depth.to_numpy())
            reference.append(z/norm.median_ref.to_numpy())
        v=np.column_stack(counts)
        yield mode,samples,{'ratio':v,'meanlog':np.log2(.25+v),'relative_level':np.column_stack(reference)}


def summarize(signal,w,names,d,model,results,libraries):
    draw=chromosome_draws(d.chrom.to_numpy())
    mass=draw(w)
    if mass.min()<=0:
        raise ValueError(('no support under resampling',model))
    values=w.T@signal
    by_chr=np.stack([draw(signal*q[:,None])/mass[:,j,None] for j,q in enumerate(w.T)],axis=1)
    if model['scale']=='ratio':
        assert min(values.min(),by_chr.min())>0
        theta=np.log2(values)
        boot=np.log2(by_chr)
    else:
        theta=values
        boot=by_chr
    lo=theta[1]-theta[0]
    hi=theta[3]-theta[2]
    low_sample=boot[:,1]-boot[:,0]
    high_sample=boot[:,3]-boot[:,2]
    difference=hi-lo
    np.testing.assert_allclose(difference,(theta[3]-theta[1])-(theta[2]-theta[0]),atol=1.e-8)
    grouped=[('lower_ub',lo,low_sample),('higher_ub',hi,high_sample),
             ('interaction',difference,high_sample-low_sample)]
    for tag,x,samples in grouped:
        test=estimate([x[:8],x[8:]])
        bounds=intervals(samples,'all')
        results.append(dict(**model,contrast=tag,**test,**bounds))
    for i,k in enumerate(names):
        libraries.append(dict(**model,sample=k,stage='P12' if i<8 else 'adult',
                         condition='ctrl' if i%8<4 else 'mut',rep=i%4+1,
                         **dict(zip(ORDER,values[:,i],strict=True)),low=lo[i],high=hi[i],difference=difference[i]))


def run(panel):
    key='cross_'+panel
    d=read(TAB/f'{key}_positions.tsv.gz')
    q=read(TAB/f'{key}_weights.tsv.gz')
    results=[];libraries=[];tests=[]
    for method,names,signals in data(panel,d):
        for (definition,fit),weights in q.groupby(['definition','method']):
            weights=weights.reset_index(drop=True)
            assert weights.landmark.equals(d.landmark) and weights.chrom.equals(d.chrom)
            assert weights.center.equals(d.center) and weights.positive.equals(d.positive)
            assert weights.usable_splits.nunique()==1
            w=weights[ORDER].to_numpy()
            np.testing.assert_allclose(w.sum(axis=0),1.,atol=1e-8)
            assert np.all(w[~d.positive,2:]==0) and np.all(w[d.positive,:2]==0)
            for scale,y in signals.items():
                model=dict(panel=panel,definition=definition,fit=fit,mode=method,scale=scale,
                           n_eligible=len(d),splits=weights.usable_splits.iat[0],
                           positive=(w.sum(axis=1)>0).sum(),nchrom=d.chrom.nunique())
                summarize(y,w,names,d,model,results,libraries)
    table=pd.DataFrame(results)
    assert not table.duplicated(['definition','fit','mode','scale','contrast']).any()
    print(table[table.scale.eq('ratio')].pivot(index=['definition','fit','mode'],
              columns='contrast',values='adult').round(3).to_string())
    print(table[table.contrast.eq('interaction')&table.fit.eq('matched')][['definition','mode','scale','early',
            'adult','adult_low','adult_high','adult_chr_low','adult_chr_high','interaction','low','high']].round(4).to_string(index=False))
    write(table,TAB/f'{key}_effects.tsv')
    write(pd.DataFrame(libraries),TAB/f'{key}_samples.tsv.gz')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('panel',choices=list(LABELS))
    run(cli.parse_args().panel)
