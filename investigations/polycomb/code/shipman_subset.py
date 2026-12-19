# investigations/polycomb/code/shipman_subset.py
"""Compare the completed identical-read sensitivity with the full six-sample laboratory-reference analysis.

Only IP replicate 1 and inputs 1 and 2 were reprocessed with the alternative
index before the stopping decision. No biological interval is possible.
"""
import numpy as np
import pandas as pd

from depletion_verify import run as verify
from helpers import TAB,read,write
from shipman_both import counts,effects,genomic,weight_extremes,regions,FULL,STUDY


def run():
    verify(available=True)
    grid=pd.read_parquet(STUDY/'regions.parquet',use_threads=False)
    assert grid.index.equals(pd.RangeIndex(len(grid)))
    all_data,baseline=counts(grid,STUDY)
    full_data,full=counts(grid,FULL,available=True)
    old=read(TAB/'shipman_read_quality.tsv').rename(columns={'accession':'run','definition':'method'})
    linked=old.merge(baseline,on=['run','mark','rep','method'],validate='1:1')
    assert len(linked)==18 and len(full)==9
    for first,second in [('autosomal_pairs','auto'),('used','selected'),('full_bins','placed'),('unmasked','eligible')]:
        np.testing.assert_array_equal(linked[first],linked[second])
    qc=pd.concat([baseline.assign(reference='hard'),full.assign(reference='full')],ignore_index=True)
    write(qc,TAB/'shipman_subset_counts.tsv')
    source=read(TAB/'shipman_sources.tsv')
    names={k:t.sort_values('rep').gsm.to_list() for k,t in source[source.condition=='QuiKO'].groupby('mark')}
    orig=read(TAB/'shipman_input_effects.tsv')
    rows=[]
    for area in ['intergenic','no_islands','all']:
        d=grid[grid.valid&regions(area,grid)]
        for select,other in [('H3K27me3','H3K9me3'),('H3K9me3','H3K27me3')]:
            for j,gsm in enumerate(names[select][:2],1):
                signal=d[gsm].to_numpy(dtype=float)
                # Match the original double-precision averaging before ranking.
                matched=d[names[other]].to_numpy(dtype=float).mean(axis=1)
                if j==1:
                    old=d[names[other]].mean(axis=1).to_numpy()
                    before=pd.qcut(old,5,labels=False,duplicates='drop')
                    after=pd.qcut(matched,5,labels=False,duplicates='drop')
                    print('Ranking audit',area,select,old.dtype,matched.dtype,'changes',int((before!=after).sum()),flush=True)
                for mode in ['adjusted','nearby','gc','unadjusted']:
                    weights=weight_extremes(d,signal,matched,mode)
                    for metric in ['mq30','mq3','dedup']:
                        earlier=orig[(orig.region==area)&(orig.selector==select)&(orig.rep==j)&
                              (orig.match==mode)&(orig.IP=='resampled')&(orig['filter']==metric)].iloc[0]
                        keep={}
                        for name,raw in [('hard',all_data),('full',full_data)]:
                            keys=[('input',1),('input',2),('H3K36me3',1)]
                            if name=='hard':
                                keys.extend([('input',3),('H3K36me3',2),('H3K36me3',3)])
                            y=np.column_stack([raw[metric,key,rep][d.index] for key,rep in keys])
                            _,_,effect,drop=effects(d,weights,y)
                            if name=='hard':
                                difference=effect[[2,4,5]].mean()-effect[[0,1,3]].mean()
                                np.testing.assert_allclose(difference,earlier.effect,atol=1.e-8)
                            keep[name]=effect[:3],drop[:,:3]
                        keep['change']=tuple(a-b for a,b in zip(keep['full'],keep['hard'],strict=True))
                        for label,(z,omitted) in keep.items():
                            delta=z[2]-z[:2].mean()
                            delete=omitted[:,2]-omitted[:,:2].mean(axis=1)
                            lo,hi=genomic(delete,delta)
                            rows.append(dict(region=area,selector=select,selector_rep=j,match=mode,method=metric,
                                 index=label,n=len(d),upper=int((weights[0]>0).sum()),lower=int((weights[1]>0).sum()),
                                 input_1=z[0],input_2=z[1],ip_1=z[2],estimate=delta,chr_low=lo,
                                 chr_high=hi,hard_six_prior=earlier.effect))
    result=pd.DataFrame(rows)
    write(result,TAB/'shipman_subset_contrasts.tsv')
    print(result[(result.region=='intergenic')&(result.selector=='H3K27me3')&
                 (result.match=='adjusted')&(result.method=='mq30')].round(5).to_string(index=False))


if __name__=='__main__':
    run()
