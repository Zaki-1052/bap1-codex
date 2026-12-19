# investigations/polycomb/code/visibility.py
"""Measure reference availability around summits and the quiet-region controls."""
from pathlib import Path
import numpy as np
import pandas as pd

from helpers import AUTO, LENGTHS, TAB, read, write
from mask_intervals import Hidden, get_mask

COVARIATES=['mask401','mask1001','fraction','fraction_sq','clear_mid','clear_max','interruptions',
            'usable180','usable350']
EXTRA=200


def continuous(v):
    # Runs of consecutive unmasked bases in one half-open interval, bounded by the interval itself.
    ends=np.flatnonzero(np.diff(np.r_[False,~v,False]))
    spans=ends[1::2]-ends[::2]
    assert int(spans.sum())==len(v)-v.sum()
    mid=len(v)//2
    i=np.flatnonzero((ends[::2]<=mid)&(ends[1::2]>mid))
    assert len(i)==int(not v[mid])
    return spans[i].sum(), spans.max(initial=0), len(spans)


def coverage(d, masks):
    assert d.start.ge(EXTRA).all() and d.end.add(EXTRA).le(d.chrom.map(LENGTHS)).all()
    assert (d.end-d.start).nunique()==1
    width=int((d.end-d.start).iat[0])
    records=[]
    for chrom,cols in d.groupby('chrom').indices.items():
        mask=masks[chrom]
        check=Hidden(mask)
        raw=np.zeros(LENGTHS[chrom]+1,dtype=bool)
        # Alternate start and end events. The running parity marks hidden positions.
        raw[mask.ravel()]=True
        bad=np.cumsum(raw,dtype='i4')%2==1
        assert bad.sum()==(mask[:,1]-mask[:,0]).sum()
        for first in range(0,len(cols),500):
            idx=cols[first:first+500]
            start=d.start.to_numpy()[idx]
            v=bad[start[:,None]+np.arange(-EXTRA,width+EXTRA)[None,:]]
            windows=v[:,EXTRA:-EXTRA]
            np.testing.assert_array_equal(windows.sum(axis=1),check.covered(start,start+width))
            center=EXTRA+width//2
            subset=dict(mask401=v[:,center-200:center+201].mean(axis=1),
                        mask1001=v[:,center-500:center+501].mean(axis=1),fraction=windows.mean(axis=1))
            subset['fraction_sq']=subset['fraction']**2
            runs=np.asarray([continuous(row) for row in windows])
            subset['clear_mid']=runs[:,0]/width
            subset['clear_max']=runs[:,1]/width
            subset['interruptions']=runs[:,2]
            csum=np.pad(v.cumsum(axis=1,dtype='i4'),[(0,0),(1,0)])
            for span in [180,350]:
                # For the left-of-center midpoint convention, the left end lies at m - (span-1)//2.
                a=EXTRA-(span-1)//2
                b=a+span-101
                first_mate=csum[:,a+101:a+101+width]-csum[:,a:a+width]
                last_mate=csum[:,b+101:b+101+width]-csum[:,b:b+width]
                usable=(first_mate+last_mate==0)
                for r in [0,len(idx)-1]:
                    j=width//3
                    assert usable[r,j]==(not(v[r,j+a:j+a+101].any() or v[r,j+b:j+b+101].any()))
                subset[f'usable{span}']=usable.mean(axis=1)
            frame=pd.DataFrame(subset, index=idx)
            records.append(frame)
    merged=pd.concat(records).sort_index()
    assert merged.columns.tolist()==COVARIATES and merged.index.equals(d.index)
    assert np.isfinite(merged.to_numpy()).all()
    return pd.concat([d,merged],axis=1)


def run():
    mapping=get_mask()
    locations=read(TAB/'mask_windows.tsv.gz')
    x=locations[locations.panel.eq('summit')].reset_index(drop=True).copy()
    assert x.key.is_unique and (x.end-x.start).eq(4001).all()
    t=read(TAB/'laas_all_regions.tsv.gz')
    y=t[t.quiet|t.expressed_3].reset_index(drop=True)
    assert y.quiet.sum()==1477 and y.expressed_3.sum()==124
    assert (y.end-y.start).eq(4000).all()
    a=coverage(x,mapping)
    np.testing.assert_allclose(a.fraction,a.masked/a.bp)
    b=coverage(y,mapping)
    write(a.rename(columns={'key':'landmark'}),TAB/'visibility_summit.tsv.gz')
    write(b,TAB/'visibility_quiet.tsv.gz')
    print('summits',len(a))
    print(a[COVARIATES].describe().round(4))
    for key in ['quiet','wt_high','wt_low','both_upper_quartile','expressed_3']:
        subset=b[b[key]]
        print(key,len(subset),subset[COVARIATES].mean().round(4).to_dict())


if __name__=='__main__':
    run()
