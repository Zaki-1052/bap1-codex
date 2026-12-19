# investigations/polycomb/code/conway_peak_visibility.py
"""How much do the rare supplied K36me2 calls contribute to the clean mESC analysis grid?"""
import numpy as np
import pandas as pd

from conway_align import PROFILE,PRODUCTS,SRC
from conway_bins import BINS,aggregate
from helpers import AUTO,COLUMNS,TAB,read,write,bed,overlap_mask,hash_file
from mask_intervals import Hidden,get_mask


def run():
    assert PROFILE=='full'
    meta=read(TAB/'conway_libraries.tsv')
    source=read(TAB/'conway_peak_sources.tsv').set_index('gsm')
    pilot=read(TAB/'conway_pilot_qc.tsv').set_index('gsm')
    sample=meta[meta['step'].eq(1)].iloc[0]
    old=source.loc[sample.gsm]
    path=SRC/'peaks'/old.file.split('/')[-1]
    assert hash_file(path)==old.sha256
    intervals=bed(path)
    p=intervals[intervals.chrom.isin(AUTO)].copy().reset_index(drop=True)
    assert len(intervals)==old.n
    print('peaks',len(p),'of',len(intervals))
    q=aggregate(pd.read_parquet(BINS,use_threads=False),50)
    clean=q[~q.masked].copy()
    p['clean50']=overlap_mask(p,clean)
    p['active50']=overlap_mask(p,clean[clean.active])
    mask=get_mask()
    p['hidden']=0
    for c,j in p.groupby('chrom').indices.items():
        p.loc[j,'hidden']=Hidden(mask[c]).covered(p.loc[j,'start'].to_numpy(),p.loc[j,'end'].to_numpy())
    p['fraction']=p.hidden/(p.end-p.start)
    for tag,root in [('hard',SRC),('full',PRODUCTS)]:
        f=root/'aligned'/(sample.run_accession+'.parquet')
        d=pd.read_parquet(f,use_threads=False)
        mid=d.left.to_numpy(dtype='i8')+(d.span.to_numpy(dtype='i8')-1)//2
        points=pd.DataFrame(dict(chrom='chr'+d.ch.astype(str),start=mid,end=mid+1))
        contained=overlap_mask(points,p)
        if tag=='full':
            assert contained.sum()==pilot.at[sample.gsm,'n_in_peaks']
        for mode,where in [('all',np.ones(len(d),bool)),('distinct',~d.duplicate.to_numpy())]:
            flag=contained & where
            d0=points[flag].copy().reset_index(drop=True)
            visible=overlap_mask(d0,clean)
            active=overlap_mask(d0,clean[clean.active])
            print(tag,mode,'retained',where.sum(),'within supplied K36 peaks',flag.sum(),
                  'analytical 50kb grid',visible.sum(),'active 50kb grid',active.sum(),flush=True)
            y=np.zeros(len(p),int)
            for c,i in p.groupby('chrom').indices.items():
                positions=np.sort(d0.loc[d0.chrom.eq(c),'start'])
                y[i]=np.searchsorted(positions,p.end.iloc[i])-np.searchsorted(positions,p.start.iloc[i])
            p[tag+'_'+mode]=y
    print(p[['clean50','active50','fraction','hard_all','full_all','full_distinct']].describe(include='all').to_string())
    write(p,TAB/'conway_pilot_called_sites.tsv')


if __name__=='__main__':
    run()
