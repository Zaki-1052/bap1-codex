# investigations/polycomb/code/residue_sources.py
"""Trace the 760-gene result from the original active coordinates to measurements.

Count complete, distinct coding-gene overlaps by direct enumeration. Read
unbinned BigWig values and assign existing fragments to disjoint windows
with edge parity. These calculations avoid the original profile tables and
interval operations. They still use the same biological material and alignments.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pyarrow as pa
import pyarrow.parquet as pq
import pysam

from common import AUTO, FA, OUT, R, W, read, write, hash_file
from track_catalog import path_for

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
ROOT=Path(os.environ['PC'])/'results'
LARGE=Path(os.environ['PCWORK'])
RNA=R/'investigations/rna/tables'
MARKS={'ac':5,'atac':6,'ub':6,'k36me2':6,'k36me3':6}
CHECKS=[]


def exact_tracks(sites,marks,whole):
    """Only the five control ac tracks need to be measured on all 4,752 loci."""
    catalog=read(R/'manifests/chromatin_tracks.tsv')
    q=read(OUT/'tracks_qc.tsv')[['track','sha256']].drop_duplicates().set_index('track',verify_integrity=True)
    k36=read(ROOT/'k36_metadata.tsv').set_index('track',verify_integrity=True)
    output={}
    source=sites.sort_values(['chrom','start'])
    for mark in marks:
        for gt in ['ctrl','mut']:
            if (whole and gt=='mut') or (not whole and mark=='ac' and gt=='ctrl'):
                continue
            if mark=='atac' and gt=='mut':
                continue
            rows=catalog[(catalog.stage=='adult')&(catalog.mark==mark)&(catalog.condition==gt)]
            assert sorted(rows.replicate)==list(range(1,MARKS[mark]+1))
            for r in rows.itertuples(index=False):
                p=path_for(r)
                assert p.stat().st_size==r.size and hash_file(p)==q.at[r.track,'sha256']
                if mark.startswith('k36'):
                    row=k36.loc[r.track]
                    assert (row.condition,row.rep,row["plot"])==(gt,r.replicate,p.name)
                    assert row.filename_conflict==(row.dba_id=='S8mut4')
                field=f'{mark}_{gt}_{r.replicate}'
                with pyBigWig.open(str(p)) as track:
                    mean=[np.mean(track.values(v.chrom,v.start,v.end,numpy=True),dtype='f8')
                          for v in source.itertuples(index=False)]
                assert len(mean)==len(sites) and np.isfinite(mean).all() and min(mean)>=0
                # The original regional means are stored in 32-bit floating point.
                signal=pd.Series(mean,index=source.index).reindex(sites.index)
                output[field]=np.log2(1.+signal.astype('f4').astype('f8'))
                CHECKS.append(dict(field=field,key=r.track,path=p,sha256=q.at[r.track,'sha256'],
                             n_windows=len(signal),mean_raw=signal.mean(),depth=np.nan))
                print('BigWig',r.track,len(signal),flush=True)
    return pd.DataFrame(output)


def unique_hit(sites,genes):
    idx=np.full(len(sites),-1)
    for chrom,ii in sites.groupby('chrom').indices.items():
        g=genes[genes.chrom==chrom]
        first=g.start.to_numpy()
        last=g.end.to_numpy()
        for j in ii:
            start=sites.start.iat[j]
            end=sites.end.iat[j]
            hits=np.flatnonzero((first<end)&(start<last))
            if len(hits)==1 and first[hits[0]]<=start and last[hits[0]]>=end:
                idx[j]=g.index[hits[0]]
    print('Contained in one coding gene',int((idx>=0).sum()))
    return idx


def locations():
    sites=read(ROOT/'joint_sites_all.tsv.gz')[['landmark','chrom','center']].copy()
    assert len(sites)==4752 and sites.landmark.is_unique
    sites['start']=sites.center-2000
    sites['end']=sites.center+2001
    v25=read(OUT/'genes.tsv.gz')
    assert v25.ensembl.is_unique and v25.gene_type.eq('protein_coding').all()
    older=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    v10=older[(older.biotype=='protein_coding')&older.chrom.isin(AUTO)].reset_index(drop=True)
    a=unique_hit(sites,v25)
    b=unique_hit(sites,v10)
    take=(a>=0)&(b>=0)
    x=v25.iloc[a[take]].reset_index(drop=True)
    y=v10.iloc[b[take]].reset_index(drop=True)
    z=sites[take].copy().reset_index(drop=True)
    same=x.ensembl.eq(y.gene_id_unversioned)&x.strand.eq(y.strand)
    same&=~x.ensembl.isin(v10[v10.gene_id_unversioned.duplicated(keep=False)].gene_id_unversioned)
    z['id10']=y.gene_id
    z['ensembl']=x.ensembl
    z['length']=x.end-x.start
    z['pos']=np.abs(z.center-np.where(x.strand=='+',x.start,x.end-1))/z.length
    ac=exact_tracks(sites,['ac'],True)
    z['ac_c']=ac.mean(axis=1).to_numpy()[take].astype('f4')
    z=z[same].sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates('ensembl')
    model=read(RNA/'salmon_joint_adjusted_adult_genotype.tsv').set_index('gene_id',verify_integrity=True)
    called=model.loc[z.id10]
    assert np.all(called.gene_id_unversioned.to_numpy()==z.ensembl)
    z=z[(called.in_model&called.baseMean.ge(100)).to_numpy()]
    for name in ['adult_genotype','early_genotype','genotype_age_interaction']:
        m=read(RNA/f'salmon_joint_adjusted_{name}.tsv').set_index('gene_id').loc[z.id10]
        assert m.in_model.all() and m.log2FoldChange.notna().all()
    reference=read(ROOT/'residue_genes_initial_locations.tsv')
    assert len(reference)==len(z)==760 and z.landmark.is_unique and z.id10.is_unique
    z=z.set_index('landmark').loc[reference.landmark].reset_index()
    for k in ['chrom','start','end','center','id10','ensembl','length']:
        np.testing.assert_array_equal(z[k],reference[k])
    for k in ['pos','ac_c']:
        np.testing.assert_allclose(z[k],reference[k],rtol=0,atol=1.e-6)
    controls=ac.set_axis(sites.landmark).loc[z.landmark].reset_index(drop=True)
    print('Verified all 760 coordinates, gene identities and the control H3K27ac selection',flush=True)
    return pd.concat([z,controls],axis=1),reference


def raw_counts(sites,tag):
    roster=read(ROOT/f'coding_{tag}_libraries.tsv')
    primary=read(R/'investigations/fragments/results/public_metadata.tsv').set_index('run_accession',verify_integrity=True)
    mark='H3K27me1' if tag=='me1' else 'H3K27me3'
    assert len(roster)==8 and roster.rep.tolist()==[1,2,3,4]*2
    ranges={}
    for name,group in sites.groupby('chrom'):
        x=group.sort_values('start')
        # Odd insertion slots are within a window, even slots lie between windows.
        edges=x[['start','end']].to_numpy().ravel()
        assert (np.diff(edges)>=0).all()
        ranges[int(name[3:])]=x.index.to_numpy(),edges
    columns={}
    for r in roster.itertuples(index=False):
        p=(W/'retained/fragments' if tag=='me1' else LARGE/'fragments')/(r.key+'.parquet')
        assert hash_file(p)==r.sha256
        label=f'{mark}Late{r.condition.capitalize()}{r.rep}'
        assert label==r.label==primary.at[r.key,'public_name']
        assert r.sex==primary.at[r.key,'sex'] and r.age==primary.at[r.key,'age']
        raw=np.zeros(len(sites),dtype=int)
        n=total=0
        for block in pq.ParquetFile(p).iter_batches(batch_size=1_000_000,use_threads=False,
                                                       columns=['ch','left','span','mapq']):
            total+=len(block)
            ch,left,span,mq=(v.to_numpy(zero_copy_only=False) for v in block.columns)
            assert np.min(span)>0 and ch.min()>=1 and ch.max()<=19
            for c in np.unique(ch):
                idx=(mq>=30)&(ch==c)
                n+=idx.sum()
                # Choose the earlier central base of an even-length fragment.
                position=left[idx].astype('i8')+(span[idx].astype('i8')+1)//2-1
                rows,edges=ranges[c]
                bins=np.searchsorted(edges,position,side='right')
                raw[rows]+=np.bincount(bins,minlength=len(edges)+1)[1::2]
        assert total==r.expected and n==r.map30
        field=f'{tag}_{r.condition}_{r.rep}'
        columns[field+'_N']=raw
        columns[field]=np.log2(.25+raw*1.e6/n)
        CHECKS.append(dict(field=field,key=r.key,path=p,sha256=r.sha256,
                             n_windows=len(sites),mean_raw=raw.mean(),depth=n))
        print('Direct counts',tag,r.key,n,raw.sum(),flush=True)
    return pd.DataFrame(columns)


def run():
    d,expected=locations()
    other=exact_tracks(d,list(MARKS),False)
    assert not set(other)&set(d)
    d=pd.concat([d,other,raw_counts(d,'me1'),raw_counts(d,'adult')],axis=1)
    with pysam.FastaFile(str(FA)) as full, pysam.FastaFile(str(Path(os.environ.get(
            'MM10_INDEX','/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10')))+'.fa') as masked:
        sequence=[full.fetch(v.chrom,v.start,v.end).upper() for v in d.itertuples(index=False)]
        hidden=[masked.fetch(v.chrom,v.start,v.end).upper() for v in d.itertuples(index=False)]
    assert all(len(seq)==4001 and 'N' not in seq for seq in sequence)
    # In models.inputs, the sequence covariates are taken from 'near'
    # (summit +/- 500 bp). The masking fraction uses the full 4,001 bp.
    near=[v[1500:2501] for v in sequence]
    gc=[(seq.count('G')+seq.count('C'))/1001 for seq in near]
    d['hidden']=[seq.count('N')/4001 for seq in hidden]
    d['gc']=np.asarray(gc,dtype='f4').astype('f8')
    d['ln_length']=np.log(d.length)
    meas=read(ROOT/'rebalance/inventory.tsv').set_index('name')
    store=ROOT/'rebalance/arrays.npz'
    assert hash_file(store)==meas.at[store.name,'sha256']
    errors=[]
    with np.load(store,allow_pickle=False) as z:
        ix=pd.Index(z['landmark']).get_indexer(d.landmark)
        assert ix.min()>=0 and len(np.unique(ix))==len(d)
        for track,target in [('k36me2','k'),('k36me3','k36me3'),('me1','m'),('adult','adult_log')]:
            for j,group in enumerate(['ctrl','mut']):
                for i in range(z[target].shape[2]):
                    key=f'{track}_{group}_{i+1}'
                    delta=np.abs(d[key]-z[target][ix,j,i])
                    assert delta.max()<2.e-6,(key,delta.max())
                    if track in ['me1','adult']:
                        np.testing.assert_array_equal(d[key+'_N'],z[track+'_counts'][ix,j,i])
                    errors.append(dict(source=target,field=key,n=len(d),maximum=delta.max()))
    for track in ['ac','ub','atac']:
        def mean(group):
            return d[[f'{track}_{group}_{r+1}' for r in range(MARKS[track])]].mean(axis=1)
        d[track+'_c']=mean('ctrl').astype('f4').astype('f8')
        if track!='atac':
            d[track+'_d']=(mean('mut')-mean('ctrl')).astype('f4').astype('f8')
    for key in ['gc','hidden','ub_c','ac_c','ub_d','ac_d','atac_c','ln_length']:
        delta=np.abs(d[key]-expected[key])
        assert delta.max()<2.e-6,(key,delta.max())
        errors.append(dict(source='gene_covariate',field=key,n=len(d),maximum=delta.max()))
    assert d.columns.is_unique and len(CHECKS)==68
    write(pd.DataFrame(CHECKS),ROOT/'residue_recount_sources.tsv')
    write(pd.DataFrame(errors),ROOT/'residue_recount_errors.tsv')
    write(d,ROOT/'residue_recount_values.tsv.gz')
    print('All source checks passed',len(CHECKS),'source files',len(d),'genes')
    print(pd.DataFrame(errors).groupby('source').maximum.max())


if __name__=='__main__':
    run()

