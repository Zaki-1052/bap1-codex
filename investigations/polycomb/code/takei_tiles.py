# investigations/polycomb/code/takei_tiles.py
"""Measure control and genotype responses on exactly the 200 kb regions of the tissue atlas."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from anchors import (AUTO, COLUMNS, FA, GAPS, HOLDOUT, LENGTHS, OUT, R, TAB, bed, clean,
                     counts, find_overlaps, hash_file, overlap_mask, read, tracknames, write)
from age_interaction import ordered_tracks
from k36split import RNA, RNA_LIB
from mask_intervals import get_mask, Hidden
from measure import BASE
from regional_grid import LAAS, PUBLIC, harmonic
from regional_measures import jratio
from side_response import K36_ALL
from takei_reference import STUDY, CROSSWALK, LOCI

LAB=STUDY/'laboratory.parquet'
SAMPLE=STUDY/'laboratory_samples.parquet'
COVERAGE=STUDY/'locus_coverage.parquet'
SHARED=R/'investigations/contacts/results'
POINTS=['ub','ac','me3','k36me2','k36me3','ring','atac','z']
MEASURES={'P12':['ub','ac','me3'],'adult':POINTS}


def lab_tracks():
    tracks={}
    for age,marks in MEASURES.items():
        for mark in marks:
            k=mark if age=='adult' else 'early_'+mark
            if mark=='k36me2':
                names=K36_ALL
            elif mark=='me3':
                names=ordered_tracks(age)
            else:
                names=[t for gt in ['ctrl','mut'] for t in tracknames(mark,gt,age)]
            assert len(names)%2==0 and len(names)>=6
            assert all('_ctrl_' in t for t in names[:len(names)//2])
            assert all('_mut_' in t for t in names[len(names)//2:])
            tracks[k]=names
    assert len(tracks['k36me2'])==12 and len(tracks['me3'])==8
    return tracks


def public_tracks():
    files=pd.concat([read(TAB/'matlik_tracks.tsv'),LAAS],ignore_index=True)
    assert len(files)==files.gsm.nunique()==41
    sources={}
    for r in files.itertuples(index=False):
        name=PUBLIC/f'{r.gsm}.npz'
        assert hash_file(name)==r.product_sha
        sources[r.gsm]=np.load(name)
    design=harmonic()
    assert set(sources)==set(design.ip)|set(design.input_gsm)
    return sources


def by_chrom(chrom,bin_frame,loci,files,lab,genome,mask):
    print('processing',chrom,flush=True)
    ensure=bin_frame.set_index('bin_id')
    target=loci[loci.chrom.eq(chrom)&loci.in_medians]
    tilefile=BASE/'tiles'/f'{chrom}.parquet'
    x=pd.read_parquet(tilefile,columns=[*COLUMNS,'nref',*lab],use_threads=False)
    assert len(x)==(LENGTHS[chrom]+999)//1000
    np.testing.assert_array_equal(x.start,np.arange(len(x))*1000)
    lab_values=x[lab].to_numpy('f8')
    markers=np.column_stack([f[chrom] for f in files.values()])
    assert len(x)==len(markers)
    signals=np.column_stack([lab_values,markers]).astype('f8')
    assert np.isfinite(signals).all() and signals.min()>=0
    names=lab+list(files)
    # Restrict regional totals to intervals that contain actual DNA FISH probes, and retain
    # only 1 kb tiles outside the original shared genome masks and assembly gaps.
    tidy=(clean(x[COLUMNS]).clean&~overlap_mask(x,bed(GAPS))&(x.end-x.start==1000)).to_numpy()
    blocks=(target.start.to_numpy()[:,None]//1000+np.arange(25)[None,:]).ravel()
    assert np.unique(blocks).size==len(blocks)
    bins=np.repeat(ensure.index.get_indexer(target.bin_id),25)
    assert bins.min()>=0 and bins.max()<len(ensure)
    np.testing.assert_array_equal(np.bincount(bins,minlength=len(ensure)),ensure.n_loci*25)
    assert np.array_equal(blocks//200,ensure.start.to_numpy()[bins]//200000)
    keep=tidy[blocks]
    accepted=blocks[keep];index=bins[keep]
    n=np.bincount(index,minlength=len(ensure))
    y=np.zeros((len(ensure),len(names)))
    np.add.at(y,index,signals[accepted])
    y[n==0]=np.nan
    np.divide(y,n[:,None],out=y,where=n[:,None]>0)
    # Check five individual regions independently from their nominal coordinates.
    complete=np.flatnonzero(ensure.complete.to_numpy()&(n>0))
    assert len(complete)>5
    for j in complete[np.linspace(0,len(complete)-1,5,dtype=int)]:
        use=(x.start.to_numpy()>=ensure.start.iat[j])&(x.end.to_numpy()<=ensure.end.iat[j])&tidy
        assert use.sum()==n[j]
        np.testing.assert_allclose(y[j],signals[use].mean(axis=0,dtype='f8'),atol=1e-7)
    cover=np.bincount(index,weights=x.nref.to_numpy()[accepted],minlength=len(ensure))
    hard=Hidden(mask)
    v=hard.covered(x.start.to_numpy()[accepted],x.end.to_numpy()[accepted])
    hidden=np.bincount(index,weights=v,minlength=len(ensure))
    # Counting full reference GC at each retained tile is independent of the index hard mask.
    ref=genome.fetch(chrom).upper().encode()
    assert len(ref)==LENGTHS[chrom]
    stop=len(ref)//1000*1000
    raw=np.frombuffer(ref[:stop],dtype='u1').reshape(-1,1000)
    gc=((raw==ord('G'))|(raw==ord('C'))).sum(axis=1)
    assert np.max(accepted)<len(gc)
    g=np.bincount(index,weights=gc[accepted],minlength=len(ensure))
    for j in complete[::max(1,len(complete)//10)]:
        if n[j]!=200:
            continue
        a=int(ensure.start.iat[j]);b=int(ensure.end.iat[j])
        assert ref[a:b].count(b'G')+ref[a:b].count(b'C')==g[j]
        assert ref[a:b+1].count(b'CG')==cover[j]
    t=bin_frame.copy().reset_index(drop=True)
    t['clean_tiles']=n
    t['mask_bp']=hidden
    t['cg']=cover
    t['gc_bp']=g
    # Preserve every dropped bin and the exact number of represented tiles.
    t['exposure']=t.clean_tiles/200
    t['eligible']=t.clean_tiles.ge(150)&t.complete
    den=1000*t.clean_tiles.where(t.clean_tiles.gt(0))
    t['hidden']=hidden/den
    t['gc']=g/den
    t['cg_rate']=cover/den
    labels=t[['bin_id','chrom','start','end','clean_tiles','eligible']].copy()
    measured=pd.concat([labels,pd.DataFrame(y,columns=names)],axis=1)
    return t,measured,dict(chrom=chrom,file=tilefile,sha=hash_file(tilefile),n=len(t),used=t.eligible.sum())


def support(d):
    # Count GENCODE vM25 protein-coding genes and starts over the nominal full intervals.
    g=read(OUT/'genes.tsv.gz',low_memory=False)
    assert g.gene_type.eq('protein_coding').all()
    d['coding']=counts(d,g)
    d['n_start']=counts(d,g.assign(start=g.tss,end=g.tss+1))
    i,j=find_overlaps(d,g).T
    assert np.array_equal(np.bincount(i,minlength=len(d)),d.coding)
    maxlen=np.zeros(len(d),dtype='i8')
    np.maximum.at(maxlen,i,(g.end-g.start).to_numpy()[j])
    d['max_gene_bp']=maxlen
    d['gene_size']=np.log1p(maxlen/1000)
    d['start_count']=np.log1p(d.n_start)
    d['gene_count']=np.log1p(d.coding)
    d['held']=d.chrom.isin(HOLDOUT)
    return d


def attach_bins(frame):
    # Arithmetic means of log-CPM from available 25-kb intervals and mean control PC1.
    d=frame.copy()
    for label,z,cols in [('RNA',read(RNA),RNA_LIB),('PC1',read(OUT/'adult_pc1.tsv.gz'),['wt','delta'])]:
        if label=='PC1':
            z=z[z.clean].copy()
        assert z.start.mod(25000).eq(0).all() and not z.duplicated(['chrom','start']).any()
        assert np.isfinite(z[cols].to_numpy()).all()
        z['bin_id']=z.chrom+'-g'+(z.start//200000).astype(str)
        data=z.groupby('bin_id')
        order=d.bin_id
        n=data.size().reindex(order).fillna(0).to_numpy()
        assert n.max()<=8
        d[label+'_tiles']=n.astype(int)
        signals=data[cols].mean().reindex(order).to_numpy()
        signals[n<6]=np.nan
        if label=='PC1':
            d['pc_c'],d['pc_d']=signals.T
        else:
            c,m=np.split(signals,2,axis=1)
            d['rna_c']=c.mean(axis=1)
            d['rna_d']=(m-c).mean(axis=1)
    return d


def summarize(meas,meta,tracks,cells):
    use=meta.clean_tiles.gt(0)
    by={}
    first=meas.loc[use].copy()
    for key,cols in tracks.items():
        z=np.log2(1+first[cols].to_numpy())
        c,m=np.split(z,2,axis=1)
        by[key+'_c']=c.mean(axis=1)
        by[key+'_m']=m.mean(axis=1)
        by[key+'_d']=(m-c).mean(axis=1)
        if key in ['me3','early_me3','k36me2','k36me3','ac','ub']:
            groups=([0,1],[2,3]) if key in ('me3','early_me3') else (
                ([0,3,5],[1,2,4]) if key in ('k36me2','k36me3') else
                ([0,1,2],[3,4]) if key=='ac' else ([0,1,2],[3,4,5]))
            assert sorted(groups[0]+groups[1])==list(range(c.shape[1])),(key,c.shape)
            for j,sel in enumerate(groups):
                tag='A' if j==0 else 'B'
                by[key+'_c_'+tag]=c[:,sel].mean(axis=1)
                by[key+'_d_'+tag]=(m[:,sel]-c[:,sel]).mean(axis=1)
    centers=read(TAB/'regional_reference.tsv').pivot(index='chrom',columns='gsm',values='median')
    scale=centers.loc[first.chrom,cells].to_numpy()
    assert scale.min()>0
    normal=jratio(np.log2(first[cells].to_numpy()/scale+.1),cells)
    assert set(normal).isdisjoint(by)
    stats=pd.DataFrame({**by,**normal},index=first.index)
    return pd.concat([meta,stats],axis=1)


def run():
    meta=pd.read_parquet(CROSSWALK,use_threads=False)
    meta=meta[meta.autosome].reset_index(drop=True)
    loci=pd.read_parquet(LOCI,use_threads=False)
    assert len(meta)==11836 and meta.bin_id.is_unique
    masks=get_mask()
    source=public_tracks()
    panels=lab_tracks()
    labels=sum(panels.values(),[])
    assert len(labels)==len(set(labels))
    print('laboratory inputs',panels,flush=True)
    with pysam.FastaFile(str(FA)) as ref:
        outcomes=[by_chrom(c,meta[meta.chrom.eq(c)],loci,source,labels,ref,masks[c]) for c in AUTO]
    for f in source.values():
        f.close()
    coverage,tables,files=zip(*outcomes)
    d=pd.concat(coverage,ignore_index=True)
    panel=pd.concat(tables,ignore_index=True)
    assert d.bin_id.equals(panel.bin_id) and set(d.bin_id)==set(meta.bin_id)
    d=support(d)
    d=attach_bins(d)
    full=summarize(panel,d,panels,list(source))
    assert len(full)==len(meta) and full.columns.is_unique
    print(full[['clean_tiles','eligible','cg','gc','hidden','coding','RNA_tiles','PC1_tiles']].describe(include='all').to_string())
    print('eligible with all signals',full[full.eligible].dropna().shape)
    d.to_parquet(COVERAGE,index=False,compression='zstd')
    panel.to_parquet(SAMPLE,index=False,compression='zstd')
    full.to_parquet(LAB,index=False,compression='zstd')
    write(pd.DataFrame(files),TAB/'takei_core_inputs.tsv')
    write(pd.DataFrame([dict(path=p,sha256=hash_file(p),bytes=p.stat().st_size) for p in [COVERAGE,SAMPLE,LAB]]),
          TAB/'takei_core_products.tsv')
    write(full,TAB/'takei_regional.tsv.gz')


if __name__=='__main__':
    run()
