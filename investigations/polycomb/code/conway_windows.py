# investigations/polycomb/code/conway_windows.py
"""Recount 50 kb ESC windows directly from fragments, avoiding the original 5 kb intermediates."""
import argparse
import json

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from conway_align import MARKER,READ_DATA
from conway_matrix import Panel
from helpers import AUTO,TAB,hash_file,read,write

pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def count(d,accession,expected,sha):
    record=json.loads((READ_DATA/(accession+'_complete.json')).read_text())
    source=MARKER/(accession+'.parquet')
    assert hash_file(source)==record['sha256']==sha and record['autosomes']==expected
    assert record['run']==accession and record['profile']=='full'
    y=pq.read_table(source,columns=['ch','left','span'],use_threads=False)
    assert len(y)==expected
    chrom=y['ch'].to_numpy()
    loc=y['left'].to_numpy().astype('i8')
    span=y['span'].to_numpy().astype('i8')
    assert np.min(span)>0
    # The midpoint on the [left, right) interval is assigned to the
    # earlier of its two middle bases when span is even.
    mids=(loc+(loc+span)-1)//2
    totals=np.full(len(d),-1,dtype=int)
    for c,idx in d.groupby('chrom').indices.items():
        y=np.sort(mids[chrom==int(c[3:])])
        assert len(y)>0
        begin=d.start.to_numpy()[idx]
        end=d.end.to_numpy()[idx]
        assert np.all(end[:-1]<=begin[1:])
        totals[idx]=np.searchsorted(y,end)-np.searchsorted(y,begin)
        assert totals[idx].sum()<=len(y)
    assert totals.min()>=0 and 0<totals.sum()<=len(mids)
    return totals


def main(phase):
    p=Panel(phase,50)
    raw=read(TAB/f'conway_{phase}_qc.tsv').set_index('gsm',verify_integrity=True)
    grid=p.d[['row','chrom','start','end','held','active','quiet','genic','wt_ac','wt_me3','wt_ub']].copy()
    assert (grid.end-grid.start==50000).all() and np.array_equal(grid.row,np.arange(len(grid)))
    assert set(grid.chrom)==set(AUTO)
    records=[];signals={}
    for i,m in p.meta.iterrows():
        meta=raw.loc[m.gsm]
        assert meta.run==m.run_accession and meta.autosomes==m.autosomes
        signal=count(grid,meta.run,m.autosomes,meta.sha256)
        np.testing.assert_array_equal(signal,p.raw[:,i])
        signals[m.gsm]=signal
        records.append(dict(gsm=m.gsm,run=meta.run,source_sha=meta.sha256,
                            intervals=len(grid),positive=int((signal>0).sum()),fragments=int(signal.sum()),
                            autosomes=m.autosomes,fraction=signal.sum()/m.autosomes))
        print(m.gsm,meta.run,'all counts verified',len(grid),int(signal.sum()),flush=True)
    x=pd.concat([grid,pd.DataFrame(signals)],axis=1)
    assert x.columns.is_unique
    write(x,TAB/f'conway_{phase}_50kb_counts.tsv.gz')
    write(pd.DataFrame(records),TAB/f'conway_{phase}_50kb_validation.tsv')


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('phase',choices=['first','rescue','all'])
    main(a.parse_args().phase)
