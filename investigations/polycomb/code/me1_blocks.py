# investigations/polycomb/code/me1_blocks.py
"""Count matched portions of coding genes on an oriented 25-kb grid without overlapping a second coding gene."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from anchors import AUTO,COLUMNS,FA,LENGTHS,TAB,counts,find_overlaps,hash_file,read,write
from coding_contrasts import fixed_data
from coding_counts import roster
from fragment_quant import mark_unique
from mask_intervals import Hidden,get_mask
from measure import get_signal,binned_average
from side_response import K36_ALL

WIDTH=25000
MARKER=['early','adult','me1','ac','ub','normal']
MODES=['map30','unique']


def design():
    d=read(TAB/'coding_methyl_forms.tsv.gz')
    z=d[d.eligible & d.gene_bp.ge(100000)].copy().reset_index(drop=True)
    assert len(z)==2260 and z.expressed.sum()==1471 and z.id.is_unique
    index=np.repeat(z.index,z.gene_bp//WIDTH)
    windows=z.iloc[index][['id','name','chrom','strand','start','end','gene_bp','retained_bp','expressed','in_701']].reset_index(drop=True)
    pos=windows.groupby('id').cumcount().to_numpy()
    a=windows.start.to_numpy()+pos*WIDTH
    b=windows.end.to_numpy()-(pos+1)*WIDTH
    left=np.where(windows.strand.eq('+'),a,b)
    windows['ordinal']=pos+1
    windows['n_full']=windows.gene_bp//WIDTH
    windows['internal']=windows.ordinal.gt(1)&windows.ordinal.lt(windows.n_full)
    windows['midpoint']=(pos+.5)*WIDTH/windows.gene_bp
    assert (windows.start<=left).all() and (windows.end>=left+WIDTH).all()
    windows['start']=left
    windows['end']=left+WIDTH
    windows['block']=np.arange(len(windows))
    pieces=read(TAB/'coding_segments.tsv.gz')
    pieces=pieces[pieces.scope.eq('coding')&pieces.id.isin(z.id)].reset_index(drop=True)
    assert np.all(counts(pieces,pieces)==1)
    i,j=find_overlaps(windows,pieces).T
    np.testing.assert_array_equal(windows.id.to_numpy()[i],pieces.id.to_numpy()[j])
    lo=np.maximum(windows.start.to_numpy()[i],pieces.start.to_numpy()[j])
    hi=np.minimum(windows.end.to_numpy()[i],pieces.end.to_numpy()[j])
    assert (lo<hi).all()
    selected=pd.DataFrame(dict(chrom=windows.chrom.to_numpy()[i],start=lo,end=hi,block=i,
                         id=windows.id.to_numpy()[i],bp=hi-lo))
    assert np.all(counts(selected,selected)==1)
    bp=np.bincount(i,weights=hi-lo,minlength=len(windows)).astype('i8')
    assert np.max(bp)<=WIDTH
    windows['bp']=bp
    windows['eligible']=windows.bp.ge(.8*WIDTH)
    rows=[]
    for key,m in [('all',windows),('expressed',windows[windows.expressed])]:
        for label,keep in [('complete',m.eligible),('entire',m.bp.eq(WIDTH)),('internal',m.eligible&m.internal)]:
            v=m[keep]
            number=v.groupby('id').size()
            rows.append(dict(panel=key,area=label,n_genes=m.id.nunique(),n_intervals=len(m),
                         n_retained=len(v),one=len(number),two=number.ge(2).sum(),three=number.ge(3).sum()))
    summary=pd.DataFrame(rows)
    print(summary.to_string(index=False),flush=True)
    write(summary,TAB/'me1_blocks_support.tsv')
    use=windows[windows.eligible].reset_index(drop=True)
    part=selected[selected.block.isin(use.block)].reset_index(drop=True)
    idx=pd.Index(use.block).get_indexer(part.block)
    assert np.min(idx)>=0
    np.testing.assert_array_equal(np.bincount(idx,weights=part.bp),use.bp)
    mask=get_mask()
    extra=['GC','CG','unresolved','hidden']
    raw=np.zeros((len(part),len(extra)+len(K36_ALL)),dtype='f8')
    with pysam.FastaFile(str(FA)) as ref:
        for c,t in part.groupby('chrom').indices.items():
            first=part.start.to_numpy()[t]
            last=part.end.to_numpy()[t]
            seq=ref.fetch(c)
            length=last-first
            raw[t,3]=Hidden(mask[c]).covered(first,last)
            for n,x,y in zip(t,first,last,strict=True):
                region=seq[x:y]
                raw[n,:3]=[region.count('C')+region.count('G'),seq[x:y+1].count('CG'),region.count('N')]
            for j,k in enumerate(K36_ALL,len(extra)):
                actual=get_signal(c,k)
                raw[t,j]=binned_average(actual,first,last)*length
                # Verify an off-grid interval against direct base-weighted tiling.
                midpoint=len(t)//2
                a,b=first[midpoint],last[midpoint]
                value=actual[a//50:(b+49)//50].astype(float)
                exact=value.sum()*50-value[0]*(a%50)-value[-1]*((-b)%50)
                np.testing.assert_allclose(exact,raw[t[midpoint],j],rtol=5.e-6,atol=1.e-5)
            print(c,len(t),'segments',flush=True)
    assert np.isfinite(raw).all() and raw.min()>=-1.e-5
    g=np.zeros((len(use),raw.shape[1]),dtype='f8')
    np.add.at(g,idx,raw)
    g=g/use.bp.to_numpy()[:,None]
    use=pd.concat([use,pd.DataFrame(g,columns=extra+K36_ALL)],axis=1)
    use['k36me2_change']=np.log2(g[:,10:16]+1).mean(axis=1)-np.log2(g[:,4:10]+1).mean(axis=1)
    assert use.hidden.between(0.,1.).all() and use.GC.between(0.,1.).all()
    assert np.all((use.hidden+use.unresolved)<=1.+1.e-8)
    write(windows,TAB/'me1_blocks_all.tsv.gz')
    write(use,TAB/'me1_blocks_positions.tsv.gz')
    write(part,TAB/'me1_blocks_parts.tsv.gz')


def count_one(sample,regions):
    # Check this reduction against earlier whole-gene counts at every eligible
    # gene. This independently obtains each subinterval by sorting proper midpoints.
    assert hash_file(sample.path)==sample.sha256
    table=pd.read_parquet(sample.path,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(table)==sample.expected and table.ch.is_monotonic_increasing
    groups=table.groupby('ch').indices
    data={k:np.zeros(len(regions),dtype='i4') for k in MODES}
    depth={k:0 for k in MODES}
    checked=0
    for c,i in regions.groupby('chrom').indices.items():
        v=table.iloc[groups[int(c[3:])]]
        mid=v.left.to_numpy(dtype='i8')+(v.span.to_numpy(dtype='i8')-1)//2
        assert mid.min()>=0 and mid.max()<LENGTHS[c]
        h=v.mapq.ge(30).to_numpy()
        for mark,flag in [('map30',h),('unique',h&mark_unique(v))]:
            a=mid[flag]
            ordered=np.sort(a)
            start=regions.start.to_numpy()[i]
            end=regions.end.to_numpy()[i]
            data[mark][i]=np.searchsorted(ordered,end)-np.searchsorted(ordered,start)
            depth[mark]+=len(a)
            first=i[regions.block.to_numpy()[i]>=0]
            for j in [first[0],first[len(first)//2],first[-1]]:
                exact=((a>=regions.start.iat[j])&(a<regions.end.iat[j])).sum()
                assert exact==data[mark][j]
                checked+=1
    return data,depth,checked


def count(label):
    original,m=fixed_data(label)
    meta=roster(label)
    assert m.key.equals(meta.key) and m.sha256.equals(meta.sha256)
    d=read(TAB/'me1_blocks_positions.tsv.gz')
    q=read(TAB/'me1_blocks_parts.tsv.gz')
    reference=read(TAB/'coding_segments.tsv.gz')
    reference=reference[reference.scope.eq('coding')&reference.id.isin(d.id)].assign(block=-1)
    v=pd.concat([q,reference],ignore_index=True)
    keys=d.id.drop_duplicates()
    genes=pd.Index(keys)
    blocks=pd.Index(d.block)
    all_data={k:{} for k in MODES}
    controls={k:original[original['mode'].eq(k)&original.scope.eq('coding')].set_index('id').loc[keys] for k in MODES}
    info=[]
    for j,lib in enumerate(meta.itertuples(index=False)):
        data,depth,tests=count_one(lib,v)
        for mode,raw in data.items():
            assert depth[mode]==m.at[j,mode]
            whole=np.bincount(genes.get_indexer(reference.id),weights=raw[len(q):]).astype('i8')
            np.testing.assert_array_equal(whole,controls[mode][lib.key])
            part=np.bincount(blocks.get_indexer(q.block),weights=raw[:len(q)]).astype('i8')
            assert len(part)==len(d)
            lower=np.bincount(genes.get_indexer(d.id),weights=part)
            assert np.all(lower<=whole)
            all_data[mode][lib.key]=part
        row=dict(assay=label,key=lib.key,hash=lib.sha256,comparison_genes=len(genes),test_points=tests,**depth)
        print('checked',row,flush=True)
        info.append(row)
    subsets=[]
    for mode in MODES:
        subsets.append(pd.concat([d[['id','block','bp']],pd.DataFrame(all_data[mode])],axis=1).assign(mode=mode))
    write(pd.concat(subsets,ignore_index=True),TAB/f'me1_blocks_{label}_counts.tsv.gz')
    write(pd.DataFrame(info),TAB/f'me1_blocks_{label}_validation.tsv')


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['positions',*MARKER])
    task=a.parse_args().stage
    design() if task=='positions' else count(task)
