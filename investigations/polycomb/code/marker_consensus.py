# investigations/polycomb/code/marker_consensus.py
"""Resolve differences in stored consensus data by reconstructing membership from candidate BED sets."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from helpers import AUTO,COLUMNS,CONS,DPA,TAB,bed,hash_file,read,write
from marker_regions import MARKS,STRATA,intervals
from peak_support import build

OFFSET=10**9
ENC={chrom:i for i,chrom in enumerate(AUTO,1)}


def union(values):
    # Union the peak intervals separately within each library, preserving
    # half-open coordinates. Position labels keep different chromosomes apart.
    x=values[values.chrom.isin(AUTO)].sort_values(COLUMNS)
    base=x.chrom.map(ENC).to_numpy(dtype='i8')*OFFSET
    a=base+x.start.to_numpy()
    b=base+x.end.to_numpy()
    order=np.argsort(a,kind='stable')
    a=a[order];b=b[order]
    assert len(a)>0 and np.all(a<b)
    starts=np.flatnonzero(np.r_[True,a[1:]>np.maximum.accumulate(b)[:-1]])
    left=a[starts]
    right=np.maximum.reduceat(b,starts)
    assert np.all(left[1:]>right[:-1])
    return left,right


def summary(paths):
    coords=[];weights=[]
    for i,p in enumerate(paths):
        a,b=union(bed(p))
        coords.extend([a,b])
        weights.extend([np.full(len(a),1<<i),np.full(len(b),-(1<<i))])
    positions,idx=np.unique(np.concatenate(coords),return_inverse=True)
    signal=np.bincount(idx,weights=np.concatenate(weights)).astype('i8').cumsum()
    assert np.min(signal)>=0 and np.max(signal)<(1<<len(paths)) and signal[-1]==0
    return positions,signal


def candidate(grid,use,n,minimum):
    p,m=grid
    transform=np.array([(k&use).bit_count() for k in range(64)])
    keep=transform[m]>=n
    edges=np.flatnonzero(np.diff(np.r_[False,keep]))
    starts,ends=p[edges[::2]],p[edges[1::2]]
    assert len(starts)==len(ends) and np.all(starts//OFFSET==ends//OFFSET)
    take=ends-starts>=minimum
    return starts[take],ends[take]


def encode(a,b):
    # At mm10 lengths each autosomal coordinate fits in 28 bits.
    chrom=a//OFFSET
    assert np.all(b//OFFSET==chrom) and np.all(b%OFFSET<(1<<28))
    return (chrom<<56)|((a%OFFSET)<<28)|(b%OFFSET)


def codes(d):
    x=d[d.chrom.isin(AUTO)]
    base=x.chrom.map(ENC).to_numpy(dtype='i8')*OFFSET
    return np.sort(encode(base+x.start.to_numpy(),base+x.end.to_numpy()))


def frame(a,b):
    return pd.DataFrame(dict(chrom=np.asarray(['',*AUTO])[a//OFFSET],start=a%OFFSET,end=b%OFFSET))


def scan(key,files,target,grid):
    stored=codes(target)
    combos=range(1,1<<len(files)) if key=='ub' else [(1<<len(files))-1]
    records=[]
    for mask in combos:
        subset=[i+1 for i in range(len(files)) if mask&(1<<i)]
        levels=[2] if key!='ub' else range(1,min(4,len(subset))+1)
        for n in levels:
            a,b=candidate(grid,mask,n,1)
            unique=encode(a,b)
            present=np.isin(unique,stored,assume_unique=True)
            for cutoff in ([1,150,200,201] if key!='ub' else [1,150,201]):
                take=b-a>=cutoff
                matched=np.sum(present&take)
                records.append(dict(selection=','.join(map(str,subset)),n_libraries=len(subset),threshold=n,
                     minimum=cutoff,reported=len(stored),rebuilt=take.sum(),exact=matched,
                     missed=len(stored)-matched,extra=take.sum()-matched,
                     errors=(len(stored)-matched)+(take.sum()-matched)))
    return pd.DataFrame(records)


def main():
    tests=[];comparisons=[];proof=[]
    d=read(TAB/'marker_regions.tsv.gz')
    for key,name in [*MARKS.items(),('ub4','K119ub')]:
        suffix='_v3' if key=='ub4' else ''
        sheet=DPA/f'samplesheets/{name}samples_instance{suffix}.csv'
        info=pd.read_csv(sheet,encoding='utf-8-sig')
        for gt in STRATA:
            z=info[info.Condition.eq(gt)].sort_values('Replicate')
            files=[Path(v) for v in z.Peaks]
            target=bed(CONS/f'Epi/{name}_{gt}{suffix}.bed')
            grid=summary(files)
            samples=(1<<len(files))-1
            a,b=candidate(grid,samples,2,150)
            # Independent BEDTools reconstruction used in the first pass.
            v=build(files,2)
            np.testing.assert_array_equal(encode(a,b),codes(v))
            checked=scan(key,files,target,grid).assign(mark=key,condition=gt)
            tests.append(checked)
            best=checked.sort_values(['errors','minimum','threshold']).head(5)
            print('closest assignments',key,gt,best.to_string(index=False),flush=True)
            comparisons.append(best)
            fmt=','.join(map(str,z.Replicate.to_list()))
            proof.append(dict(mark=key,condition=gt,sheet=sheet,replicate_order=fmt,paths='|'.join(map(str,files)),
                     original=len(codes(target)),exact_bedtools=len(a),min_width=min((target.end-target.start).tolist())))
            if key=='ub':
                intervals(d,frame(a,b),'ub6_'+gt)
                first,second=candidate(grid,samples,2,201)
                intervals(d,frame(first,second),'ub6_long_'+gt)
    results=pd.concat(tests,ignore_index=True)
    write(results,TAB/'marker_reconstruction.tsv')
    write(pd.concat(comparisons,ignore_index=True),TAB/'marker_reconstruction_best.tsv')
    write(pd.DataFrame(proof),TAB/'marker_reconstruction_inputs.tsv')
    for gt in STRATA:
        for name in ['ub6','ub6_long']:
            cols=[tag+'_'+gt for tag in ['adult','ac',name]]
            n=d[[k+'_any' for k in cols]].sum(axis=1)
            d[name+'_'+gt+'_none']=n.eq(0)
            d[name+'_'+gt+'_all']=n.eq(3)
            d[name+'_'+gt+'_all_below_10pct']=d[[k+'_fraction' for k in cols]].max(axis=1).lt(.1)
    write(d,TAB/'marker_regions_checked.tsv.gz')
    print('exact rules',results[results.errors.eq(0)].to_string(index=False))


if __name__=='__main__':
    main()
