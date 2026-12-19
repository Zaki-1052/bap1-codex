# investigations/polycomb/code/takei_rebuild.py
"""Reconstruct the Takei medians, thresholds and replicate agreement from labeled DNA spots."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import pyarrow.parquet as pq

from helpers import TAB,read,write,hash_file
from takei_reference import MEDIAN,FRACTION,STUDY,CROSSWALK,TYPE
from takei_spots import CELLS, SPOTS, MARKS, MEASUREMENTS
from takei_association import MAIN

TYPES=list(TYPE.values())
CHANNELS=MARKS+MEASUREMENTS
SPECIAL=['H3K27me2','H3K27me3','H3K27ac','RNAPIISer5-P','SF3A66','H4K20me3']


def metadata(phase):
    reps=[1] if phase=='first' else [1,2]
    rows=[]
    for r in reps:
        df=read(TAB/f'takei_spots_rep{r}.tsv')
        assert df.rep.eq(r).all() and df.fov.is_unique
        for a in df.itertuples(index=False):
            path=SPOTS/a.file
            assert hash_file(path)==a.sha and a.rows==pq.ParquetFile(path).metadata.num_rows
            rows.append((r,int(a.fov),path))
    bins=pd.read_parquet(CROSSWALK,use_threads=False)
    assert len(bins)==12562
    frame=pd.concat([bins[['bin_id','chrom','start','end','autosome','complete']].assign(cell_type=t)
                     for t in TYPES],ignore_index=True)
    assert len(frame)==len(TYPES)*len(bins)
    return rows,frame


def design(fields,size):
    """Identity codes are constant across all measurements, including each missing channel."""
    nbins=size//len(TYPES)
    index=[]
    for rep,fov,f in fields:
        d=pd.read_parquet(f,columns=['rep','fov','cellID','leiden','bin_number'],use_threads=False)
        assert d.rep.eq(rep).all() and d.fov.eq(fov).all()
        valid=d.bin_number.ge(0)&d.leiden.isin(CELLS)
        df=d[valid].copy()
        k=df.leiden.map(CELLS).map({label:n for n,label in enumerate(TYPES)})
        s=(k*nbins+df.bin_number).to_numpy(dtype='i4')
        assert s.min()>=0 and s.max()<size
        cells=df.cellID.to_numpy(dtype='i8')
        key=s.astype('i8')+size*cells
        distinct=np.unique(key)
        lookup=np.searchsorted(distinct,key)
        n=np.bincount(lookup)
        cell_weights=(1.0/n[lookup]).astype('f4')
        cell_count=np.bincount(distinct%size,minlength=size)
        np.testing.assert_allclose(np.bincount(s,weights=cell_weights,minlength=size),cell_count,atol=1.e-5)
        index.append(dict(file=f,rep=rep,fov=fov,take=valid.to_numpy(),group=s,
                          cell_weight=cell_weights,cell_count=cell_count))
        print(rep,fov,len(d),'in study',len(s),'cell-by-bin pairs',len(distinct),flush=True)
    return index


def columns(specs,key):
    result=[]
    for a in specs:
        y=pq.read_table(a['file'],columns=[key],use_threads=False)[key].to_numpy()
        v=y[a['take']]
        result.append(v)
    return np.concatenate(result)


def category_sums(labels,keep,size,weights=None):
    if weights is None:
        return np.bincount(labels[keep],minlength=size)
    return np.bincount(labels[keep],weights=weights[keep],minlength=size)


def means(x,n):
    return np.divide(x,n,out=np.full(len(n),np.nan),where=n>0)


def summary(specs,size,header,rep):
    pieces=[s for s in specs if s['rep']==rep or rep==0]
    ids=np.concatenate([s['group'] for s in pieces])
    n=np.bincount(ids,minlength=size)
    cell_counts=np.sum([s['cell_count'] for s in pieces],axis=0)
    assert np.all((n==0)==(cell_counts==0))
    weights=np.concatenate([s['cell_weight'] for s in pieces])
    sample={'spots':n,'cells':cell_counts}
    # Medians by spatial region and cell type replicate the submitted ensemble format.
    # A second equal-cell fraction assesses uneven numbers of detected loci per cell.
    flags={}
    for marker in CHANNELS:
        y=columns(pieces,marker)
        assert y.shape==ids.shape
        ordinary=np.isfinite(y)
        median=pd.Series(y).groupby(ids).median().reindex(np.arange(size)).to_numpy()
        present=category_sums(ids,ordinary,size)
        assert np.array_equal(np.isfinite(median),present>0)
        sample[marker]=median
        passed=(y>1.5)&ordinary
        sample['n__'+marker]=present
        sample['above__'+marker]=means(category_sums(ids,passed,size),present)
        sample['ties__'+marker]=category_sums(ids,y==1.5,size)
        if marker in SPECIAL:
            flags[marker]=passed
            # Require coverage in these paired channels to avoid counting missing calls as low.
            assert ordinary.all(),(marker,int((~ordinary).sum()))
            sample['equal_cell__'+marker]=means(category_sums(ids,passed,size,weights),cell_counts)
        if marker=='n_per_dist(um)':
            for cutoff in [.1,.2,.3,.4,.5]:
                sample[f'under_{cutoff}']=category_sums(ids,(y<cutoff)&ordinary,size)
                sample[f'equal_{cutoff}']=category_sums(ids,y==cutoff,size)
        print('group',rep,marker,'missing',int((~ordinary).sum()),'observed regions',int((present>0).sum()),flush=True)
    for label,second in [('tri','H3K27me3'),('ac','H3K27ac')]:
        for state,z in [('both',flags['H3K27me2']&flags[second]),
                        ('di_only',flags['H3K27me2']&~flags[second]),
                        ('other_only',~flags['H3K27me2']&flags[second]),
                        ('neither',~flags['H3K27me2']&~flags[second])]:
            sample[label+'_'+state]=means(category_sums(ids,z,size),n)
            sample['cell_'+label+'_'+state]=means(category_sums(ids,z,size,weights),cell_counts)
        for prefix in ['', 'cell_']:
            sums=sum(sample[prefix+label+'_'+m] for m in ['both','di_only','other_only','neither'])
            np.testing.assert_allclose(sums[n>0],1.,atol=1.e-6)
    target=pd.concat([header,pd.DataFrame(sample)],axis=1)
    return target


def record(rep):
    return STUDY/('replicate_'+str(rep)+'.parquet' if rep else 'both_replicates.parquet')


def reference(source,frame):
    target=pd.read_parquet(source,use_threads=False).set_index(['cell_type','bin_id'])
    expected=pd.MultiIndex.from_frame(frame[['cell_type','bin_id']])
    assert target.index.is_unique and target.index.isin(expected).all()
    return target.loc[expected].reset_index(drop=False)


def agreement(assembled,frame):
    old=reference(MEDIAN,frame)
    frac=reference(FRACTION,frame)
    table=[];count=[];edge=[]
    for cell in TYPES:
        valid=frame.cell_type.eq(cell)
        a=assembled[valid]
        b=old[valid]
        f=frac[valid]
        n=a.spots.to_numpy()
        m=b.edge_total.to_numpy()
        count.append(dict(cell=cell,n_bins=len(a),reported=m.sum(),reproduced=n.sum(),
                          discrepancies=(m!=n).sum(),max_abs=np.abs(m-n).max()))
        for k in CHANNELS:
            matched=a[k].notna()&b[k].notna()
            change=np.abs(a.loc[matched,k]-b.loc[matched,k])
            calc=a['above__'+k]
            inc=calc+means(a['ties__'+k].to_numpy(),a['n__'+k].to_numpy())
            residual=np.abs(f[k]-calc)
            incl=np.abs(f[k]-inc)
            table.append(dict(cell=cell,marker=k,n=len(a),nonnull=matched.sum(),
                 rho=stats.spearmanr(a.loc[matched,k],b.loc[matched,k]).statistic,
                 max_abs=change.max(),within_micro=(change<1e-6).sum(),
                 max_frac_abs=residual.max(),frac_strict=(residual<1e-8).sum(),
                 frac_inclusive=(incl<1e-8).sum(),ties=a['ties__'+k].sum()))
        for cutoff in [.1,.2,.3,.4,.5]:
            below=a[f'under_{cutoff}'].to_numpy()
            equal=a[f'equal_{cutoff}'].to_numpy()
            observed=b[f'edge_frac_{cutoff}'].to_numpy()
            err=np.abs(observed-means(below,n))
            errinc=np.abs(observed-means(below+equal,n))
            edge.append(dict(cell=cell,distance=cutoff,n=len(a),strict=(err<1e-8).sum(),
                    inclusive=(errinc<1e-8).sum(),ties=equal.sum(),max_abs=np.nanmax(err)))
    for key,rows in [('median',table),('counts',count),('edge',edge)]:
        x=pd.DataFrame(rows)
        write(x,TAB/f'takei_reconstruction_{key}.tsv')
        print(key,x.head(10).round(6).to_string(index=False),flush=True)


def correlations(records,frame):
    rows=[]
    for cell in TYPES:
        eligible=(frame.cell_type.eq(cell)&frame.autosome&frame.complete)
        for label in CHANNELS+['tri_di_only','tri_both','cell_tri_di_only','cell_tri_both']:
            for prefix in (['','above__'] if label in MARKS else ['']):
                key=prefix+label
                for threshold in [1,30]:
                    keep=eligible&records[1].spots.ge(threshold)&records[2].spots.ge(threshold)
                    match=keep&records[1][key].notna()&records[2][key].notna()
                    a=records[1].loc[match,key];b=records[2].loc[match,key]
                    if len(a)<10 or a.nunique()==1 or b.nunique()==1:
                        rows.append(dict(cell=cell,marker=key,min_spots=threshold,n=len(a),rho=np.nan,r=np.nan))
                        continue
                    rows.append(dict(cell=cell,marker=key,min_spots=threshold,n=len(a),
                      rho=stats.spearmanr(a,b).statistic,r=stats.pearsonr(a,b).statistic))
    output=pd.DataFrame(rows)
    write(output,TAB/'takei_repeatability.tsv')
    print(output[output.cell.eq('Granule')&output.min_spots.eq(30)&output.marker.isin(CHANNELS)].round(4).to_string(index=False))


def main(phase):
    files,frame=metadata(phase)
    specs=design(files,len(frame))
    results={}
    for r in ([1] if phase=='first' else [1,2,0]):
        full=record(r)
        proof=full.with_suffix('.json')
        settings=dict(code=hash_file(Path(__file__)),inputs={a.name:hash_file(a.with_suffix('.json'))
                                    for j,k,a in files if j==r or r==0})
        if proof.is_file():
            q=json.loads(proof.read_text())
            assert q['settings']==settings and q['sha']==hash_file(full)
            out=pd.read_parquet(full,use_threads=False)
        else:
            out=summary(specs,len(frame),frame,r)
            full.parent.mkdir(exist_ok=True)
            out.to_parquet(full,index=False,compression='zstd')
            proof.write_text(json.dumps(dict(settings=settings,sha=hash_file(full)),indent=2))
        assert out.bin_id.equals(frame.bin_id) and out.cell_type.equals(frame.cell_type)
        print('saved',full,out.shape,hash_file(full),flush=True)
        results[r]=out
    if phase=='both':
        agreement(results[0],frame)
        correlations(results,frame)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('phase',choices=['first','both'])
    main(cli.parse_args().phase)
