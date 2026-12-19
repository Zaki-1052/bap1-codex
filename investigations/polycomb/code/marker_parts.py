# investigations/polycomb/code/marker_parts.py
"""Partition reported H3K27me1 intervals by distances from all transcript starts and ends."""
import argparse
import gzip

import numpy as np
import pandas as pd

from coding_contrasts import fixed_data
from coding_counts import roster
from gene_sets import SOURCES,source
from helpers import AUTO,COLUMNS,LENGTHS,M,TAB,counts,hash_file,read,write
from marker_regions import MARKS,STRATA,intervals
from me1_blocks import MODES,count_one

WIDTH=2000
PARTS=['promoter','terminal','interior']
MARKERS=['me1','adult','ac','ub','k4']


def annotations():
    f=M/'abc/reference/gencode.vM25.annotation.gtf.gz'
    a=source(SOURCES['curated'])
    z=read(TAB/'h3k27me1_sources.tsv').set_index('label')
    assert hash_file(SOURCES['curated'])==z.at['curated','sha']
    a=a[a.chrom.isin(AUTO)][[*COLUMNS,'strand']].reset_index(drop=True)
    rows=[]
    with gzip.open(f,'rt') as h:
        for line in h:
            if line.startswith('#'):
                continue
            c,_,kind,start,end,_,strand,_,_=line.rstrip().split('\t')
            if c in AUTO and kind=='transcript':
                assert strand in ['+','-'] and int(start)<=int(end)
                rows.append([c,int(start)-1,int(end),strand])
    b=pd.DataFrame(rows,columns=[*COLUMNS,'strand'])
    assert len(b)>len(a) and set(b.chrom)==set(AUTO)
    records=[]
    for p,d in [(f,b),(SOURCES['curated'],a)]:
        assert d.start.ge(0).all() and d.end.le(d.chrom.map(LENGTHS)).all()
        records.append(dict(path=p,size=p.stat().st_size,sha=hash_file(p),n_autosomal=len(d)))
    write(pd.DataFrame(records),TAB/'marker_parts_transcripts.tsv')
    z=pd.concat([a,b],ignore_index=True).drop_duplicates().reset_index(drop=True)
    z['tss']=np.where(z.strand.eq('+'),z.start,z.end-1)
    z['tes']=np.where(z.strand.eq('+'),z.end-1,z.start)
    print('Annotations',len(a),len(b),'unique',len(z),flush=True)
    return z


def boundaries(pos,chrom):
    pos=np.unique(pos)
    return np.maximum(0,pos-WIDTH),np.minimum(LENGTHS[chrom],pos+WIDTH+1)


def active(first,ends,pts):
    # All 2 kb neighborhoods have the same nominal width. The clipping done at
    # chromosome ends preserves ordering of starts and ends independently.
    return (np.searchsorted(first,pts,'right')-np.searchsorted(ends,pts,'right'))>0


def regions():
    d=read(TAB/'marker_recovered.tsv.gz')
    assert len(d)==19633 and d.id.is_unique and np.all(counts(d,d)==1)
    t=annotations()
    out=[]
    for c,x in d.groupby('chrom'):
        q=t[t.chrom==c]
        a,b=boundaries(q.tss.to_numpy(),c)
        u,v=boundaries(q.tes.to_numpy(),c)
        y=x.sort_values('start')
        starts=y.start.to_numpy();ends=y.end.to_numpy()
        cut=np.unique(np.r_[a,b,u,v,starts,ends])
        first=cut[:-1];last=cut[1:]
        keep=active(starts,ends,first)
        first=first[keep];last=last[keep]
        ix=np.searchsorted(starts,first,'right')-1
        assert np.min(ix)>=0 and np.all(last<=ends[ix])
        promoter=active(a,b,first)
        terminal=active(u,v,first)
        labels=np.select([promoter,terminal],PARTS[:2],default=PARTS[2])
        # Verify the computed label at each segment's other end independently.
        for code,key in [('promoter','tss'),('terminal','tes')]:
            z=np.unique(q[key].to_numpy())
            p=last-1
            j=np.searchsorted(z,p)
            dist=np.minimum(np.abs(p-z[np.maximum(0,j-1)]),np.abs(p-z[np.minimum(j,len(z)-1)]))
            np.testing.assert_array_equal(dist<=WIDTH,promoter if code=='promoter' else terminal)
        out.append(pd.DataFrame(dict(chrom=c,start=first,end=last,id=y.id.to_numpy()[ix],area=labels)))
    w=pd.concat(out,ignore_index=True)
    # Adjacent pieces can have the same annotation even when another transcript
    # begins or ends. Merge only pieces in the same parent and the same part.
    split=w.id.ne(w.id.shift())|w.area.ne(w.area.shift())|w.start.ne(w.end.shift())
    w=w.groupby(split.cumsum()).agg(chrom=('chrom','first'),start=('start','first'),end=('end','last'),
                             id=('id','first'),area=('area','first')).reset_index(drop=True)
    assert np.all(counts(w,w)==1) and np.all(counts(w,d)==1)
    w['bp']=w.end-w.start
    # The shared interval coverage routine uses this name for the input span.
    w['gene_bp']=w.bp
    by=w.pivot_table(index='id',columns='area',values='bp',aggfunc='sum',fill_value=0).loc[d.id]
    np.testing.assert_array_equal(by.sum(axis=1).to_numpy(),d.gene_bp)
    table=d[['id','chrom','start','end','M25_gene','class','gene_bp','both_unique','hidden','gc','cg','ln_bp','ln_transcripts',
             'coding','both_multi','two_strands','unresolved','Conc_ctrl']].copy()
    for area in PARTS:
        table[area+'_bp']=by[area].to_numpy()
    peaks=read(TAB/'marker_same_threshold.bed.tsv.gz')
    for mark in MARKS:
        for group in STRATA:
            alias=mark+'_'+group
            q=peaks[peaks.mark.eq(mark)&peaks.group.eq(group)]
            intervals(w,q,alias)
            local=w.pivot_table(index='id',columns='area',values=alias+'_bp',aggfunc='sum',fill_value=0).loc[d.id]
            np.testing.assert_array_equal(local.sum(axis=1).to_numpy(),d['same_'+alias+'_bp'])
            for area in PARTS:
                table[alias+'_'+area]=local[area].to_numpy()
    table['eligible']=table.promoter_bp.ge(1000)&table.interior_bp.ge(1000)
    print(table.groupby('class').agg(total=('id','size'),eligible=('eligible','sum'),median_bp=('gene_bp','median'),
                  start_bp=('promoter_bp','median'),end_bp=('terminal_bp','median'),interior_bp=('interior_bp','median')).to_string())
    w=w[[*COLUMNS,'id','area','bp']].assign(block=np.arange(len(w)))
    write(w,TAB/'marker_parts.tsv.gz')
    write(table,TAB/'marker_parts_sites.tsv.gz')


def count(label):
    d=read(TAB/'marker_parts_sites.tsv.gz')
    q=read(TAB/'marker_parts.tsv.gz')
    s=roster(label)
    prev,depth=fixed_data(label)
    assert s.key.equals(depth.key) and s.sha256.equals(depth.sha256)
    index=pd.MultiIndex.from_product([d.id,PARTS],names=['id','area'])
    ids=index.get_indexer(pd.MultiIndex.from_frame(q[['id','area']]))
    assert ids.min()>=0
    out={};checked=[]
    ref={k:prev[prev['mode'].eq(k)&prev.scope.eq('ref_raw')].set_index('id').loc[d.id] for k in MODES}
    for mode in MODES:
        out[mode]=index.to_frame(index=False)
        out[mode]['bp']=np.bincount(ids,weights=q.bp,minlength=len(index)).astype('i8')
    for i,lib in enumerate(s.itertuples(index=False)):
        raw,n,k=count_one(lib,q)
        for mode in MODES:
            assert n[mode]==depth.at[i,mode]
            counts0=np.bincount(ids,weights=raw[mode],minlength=len(index)).astype('i8')
            out[mode][lib.key]=counts0
            composite=counts0.reshape(len(d),len(PARTS)).sum(axis=1)
            np.testing.assert_array_equal(composite,ref[mode][lib.key])
            assert not np.any((counts0>0)&out[mode].bp.eq(0).to_numpy())
        record=dict(mark=label,key=lib.key,sha256=lib.sha256,rows=len(q),region_checks=k,totals=len(d),**n)
        checked.append(record)
        print(record,flush=True)
    write(pd.concat([x.assign(mode=k) for k,x in out.items()],ignore_index=True),TAB/f'marker_parts_{label}_counts.tsv.gz')
    write(pd.DataFrame(checked),TAB/f'marker_parts_{label}_checks.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['regions',*MARKERS])
    task=p.parse_args().action
    regions() if task=='regions' else count(task)

