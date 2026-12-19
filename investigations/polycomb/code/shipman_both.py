# investigations/polycomb/code/shipman_both.py
"""Reassess the external residual IP/input contrast for the same spot draws under each reference."""
import json
import numpy as np
import pandas as pd
from scipy.stats import t

from helpers import AUTO, TAB, hash_file, read, write
from mask_intervals import Hidden,get_mask
from shipman_full import FULL, STUDY, DT, TARGET
from shipman_test import WIDTH, effects, weight_extremes, regions
from shipman_recount import estimate


def counts(grid,source,available=False):
    result={};quality=[]
    index=read(TAB/'shipman_read_sources.tsv')
    if available:
        index=index.iloc[:3]
        assert index.accession.tolist()==['SRR26115384','SRR26115387','SRR26115383']
    for row in index.itertuples(index=False):
        run=row.accession
        proof=json.loads((source/(run+'_pairs.json')).read_text())
        product=source/(run+'_pairs.bin')
        assert hash_file(product)==proof['sha'] and proof['all_pairs']==TARGET
        assert row.mark==proof['mark'] and row.rep==proof['rep']
        pair=pd.DataFrame(np.fromfile(product,DT)).sort_values(['ch','left','span','mapq'])
        midpoint=pair.left.astype('i8')+(pair.span.astype('i8')-1)//2
        duplicate=pair.duplicated(['ch','left','span'],keep='last')
        for method,filter_ in [('mq3',pair.mapq.ge(3)),('mq30',pair.mapq.ge(30)),('dedup',pair.mapq.ge(30)&~duplicate)]:
            values=np.zeros(len(grid),dtype='i8')
            for c,i in grid.groupby('chrom').indices.items():
                raw=midpoint[filter_&pair.ch.eq(int(c[3:]))].to_numpy()
                pos=np.sort(raw)
                vals=np.searchsorted(pos,grid.end.to_numpy()[i])-np.searchsorted(pos,grid.start.to_numpy()[i])
                assert vals.sum()<=len(pos)
                values[i]=vals
            assert values.min()>=0 and values.sum()<=filter_.sum()
            record=dict(run=run,mark=row.mark,rep=row.rep,method=method,auto=len(pair),
                        selected=filter_.sum(),placed=values.sum(),eligible=values[grid.valid].sum())
            result[method,row.mark,row.rep]=values
            quality.append(record)
    return result,pd.DataFrame(quality)


def genomic(scores,estimate):
    n=len(scores)
    width=t.ppf(.975,n-1)*np.sqrt((n-1)/n*np.sum((scores-scores.mean())**2))
    return estimate-width,estimate+width


def main():
    grid=pd.read_parquet(STUDY/'regions.parquet',use_threads=False)
    assert grid.index.equals(pd.RangeIndex(len(grid)))
    assert (grid.end-grid.start).eq(WIDTH).all()
    mask=get_mask()
    hidden=np.zeros(len(grid),dtype=float)
    for c,i in grid.groupby('chrom').indices.items():
        hidden[i]=Hidden(mask[c]).covered(grid.start.to_numpy()[i],grid.end.to_numpy()[i])/WIDTH
    grid['hidden']=hidden
    arms={};audit=[]
    for tag,folder in [('hard',STUDY),('full',FULL)]:
        v,quality=counts(grid,folder)
        arms[tag]=v
        audit.append(quality.assign(index=tag))
    q=read(TAB/'shipman_read_quality.tsv').rename(columns={'accession':'run','definition':'method'})
    t0=q.merge(audit[0],on=['run','mark','rep','method'],validate='1:1')
    assert len(t0)==len(q)==18
    for original,rep in [('autosomal_pairs','auto'),('used','selected'),('full_bins','placed'),('unmasked','eligible')]:
        np.testing.assert_array_equal(t0[original],t0[rep])
    meta=read(TAB/'shipman_sources.tsv')
    hits=meta[meta.condition.eq('QuiKO')]
    codes={k:x.sort_values('rep').gsm.to_list() for k,x in hits.groupby('mark')}
    earlier=read(TAB/'shipman_input_effects.tsv')
    out=[];per_sample=[]
    for region in ['intergenic','no_islands','all']:
        d=grid[grid.valid&regions(region,grid)]
        for selector,ctrl in [('H3K27me3','H3K9me3'),('H3K9me3','H3K27me3')]:
            for rep in [1,2]:
                assign=d[codes[selector][rep-1]].to_numpy(dtype=float)
                conditioning=d[codes[ctrl]].to_numpy(dtype=float).mean(axis=1)
                for adjust in ['unadjusted','gc','adjusted','nearby']:
                    w=weight_extremes(d,assign,conditioning,adjust)
                    a,b=w
                    prior=earlier[(earlier.region==region)&(earlier.selector==selector)&
                       (earlier.rep==rep)&(earlier.match==adjust)&(earlier.IP=='resampled')]
                    for method in ['mq3','mq30','dedup']:
                        key=dict(region=region,selector=selector,rep=rep,adjustment=adjust,method=method,
                                 n=len(d),n_high=(a>0).sum(),n_low=(b>0).sum(),hidden_high=a@d.hidden,hidden_low=b@d.hidden)
                        scores={};jack={}
                        for index,raw in arms.items():
                            for mark in ['input','H3K36me3']:
                                signal=np.column_stack([raw[method,mark,j][d.index] for j in [1,2,3]])
                                high,low,v,z=effects(d,w,signal)
                                scores[index,mark]=v
                                jack[index,mark]=z
                                for j in range(3):
                                    per_sample.append(dict(**key,reference=index,assay=mark,library=j+1,
                                          high=high[j],low=low[j],ratio=v[j],nz_high=(signal[a>0,j]>0).sum(),
                                          nz_low=(signal[b>0,j]>0).sum()))
                        for marker in ['input','H3K36me3']:
                            scores['change',marker]=scores['full',marker]-scores['hard',marker]
                            jack['change',marker]=jack['full',marker]-jack['hard',marker]
                        for ref in ['hard','full','change']:
                            inp=scores[ref,'input'];ip=scores[ref,'H3K36me3']
                            e,lo,hi,df=estimate(inp,ip)
                            limits=genomic((jack[ref,'H3K36me3']-jack[ref,'input']).mean(axis=1),e)
                            if ref=='hard':
                                prev=prior.loc[prior['filter'].eq(method)].iloc[0]
                                np.testing.assert_allclose([inp.mean(),ip.mean(),e,lo,hi,*limits],
                                       [prev.input_mean,prev.ip_mean,prev.effect,prev.low,prev.high,prev.chr_low,prev.chr_high],atol=1.e-8)
                            out.append(dict(**key,reference=ref,input=inp.mean(),ip=ip.mean(),estimate=e,
                                            low=lo,high=hi,df=df,chr_low=limits[0],chr_high=limits[1]))
    table=pd.DataFrame(out)
    print(table.query("region=='intergenic' and selector=='H3K27me3' and adjustment=='adjusted'").round(4).to_string(index=False))
    write(table,TAB/'shipman_both_effects.tsv')
    write(pd.concat(audit,ignore_index=True),TAB/'shipman_both_depth.tsv')
    write(pd.DataFrame(per_sample),TAB/'shipman_both_samples.tsv.gz')


if __name__=='__main__':
    main()
