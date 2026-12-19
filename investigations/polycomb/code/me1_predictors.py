# investigations/polycomb/code/me1_predictors.py
"""Recompute H3K36me2, sequence and developmental features on non-overlapping coding regions."""
import argparse

import numpy as np
import pandas as pd
import pysam

from anchors import AUTO,FA,TAB,counts,hash_file,read,write
from coding_joint import fixed_data,scores,PRIMARY
from gene_timing import RGENE
from mask_intervals import Hidden,get_mask
from me1_within import K36_ALL,HALVES,delta,inputs
from measure import binned_average,get_signal,fetch


def segment_features(d):
    pieces=read(TAB/'coding_segments.tsv.gz')
    pieces=pieces[pieces.scope.eq('coding')&pieces.id.isin(d.id)].reset_index(drop=True)
    assert np.all(counts(pieces,pieces)==1)
    ix=pd.Index(d.id).get_indexer(pieces.id)
    assert np.min(ix)>=0
    length=(pieces.end-pieces.start).to_numpy()
    np.testing.assert_array_equal(np.bincount(ix,weights=length),d.retained_bp)
    assert np.all(d.chrom.to_numpy()[ix]==pieces.chrom.to_numpy())
    assert np.all(d.start.to_numpy()[ix]<=pieces.start.to_numpy())
    assert np.all(d.end.to_numpy()[ix]>=pieces.end.to_numpy())
    mask=get_mask()
    fields=['GC','CG','hidden','unresolved',*K36_ALL]
    raw=np.zeros((len(pieces),len(fields)),dtype='f8')
    with pysam.FastaFile(str(FA)) as fa:
        for c,t in pieces.groupby('chrom').indices.items():
            seq=fa.fetch(c)
            a=pieces.start.to_numpy()[t]
            b=pieces.end.to_numpy()[t]
            for i,l,r in zip(t,a,b,strict=True):
                u=seq[l:r]
                raw[i,0]=u.count('C')+u.count('G')
                raw[i,1]=seq[l:r+1].count('CG')
                raw[i,3]=u.count('N')
            raw[t,2]=Hidden(mask[c]).covered(a,b)
            for j,k in enumerate(K36_ALL,4):
                signal=get_signal(c,k)
                raw[t,j]=binned_average(signal,a,b)*length[t]
            print(c,len(t),'coding fragments',flush=True)
    totals=np.zeros((len(d),len(fields)),dtype='f8')
    np.add.at(totals,ix,raw)
    f=pd.DataFrame(totals/d.retained_bp.to_numpy()[:,None],columns=fields)
    assert f.GC.between(0.,1.).all() and (f.hidden+f.unresolved<=1.+1.e-8).all()
    assert f.CG.between(0.,.5).all() and f[K36_ALL].min().min()>=0
    # For genes retained in full the core unmasked-region computation should
    # agree on every track despite its single-precision export.
    reference=fetch('genes','body',columns=['ensembl',*K36_ALL]).set_index('ensembl').loc[d.id]
    complete=d.retained_bp.eq(d.gene_bp).to_numpy()
    ref=reference[K36_ALL].to_numpy()[complete]
    obs=f[K36_ALL].to_numpy()[complete]
    np.testing.assert_allclose(obs,ref,rtol=4.e-6,atol=5.e-7)
    print('Whole-gene core checks',len(ref),'genes',ref.shape[1],'tracks. Max error',np.max(abs(obs-ref)))
    return f


def all_genes():
    d=read(TAB/'coding_methyl_forms.tsv.gz')
    assert d.id.is_unique and d.eligible.all() and len(d)==17936
    f=segment_features(d)
    s=read(RGENE/'public_rnaseq_biology.tsv')
    v=read(RGENE/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    assert v.index.is_unique and set(s.accession)==set(v.columns)
    m=d.paired_rna.to_numpy()
    assert d.loc[m,'id10'].is_unique
    for age,n in [('p12',5),('adult',7)]:
        use=s[s.condition.eq('ctrl')&s.stage.eq(age)]
        assert len(use)==n
        values=v.loc[d.loc[m,'id10'],use.accession].to_numpy(dtype='f8')
        assert np.isfinite(values).all() and values.min()>=0
        f.loc[m,age+'_RNA_ctrl']=np.log2(values+.5).mean(axis=1)
    sources=[TAB/'coding_methyl_forms.tsv.gz',TAB/'coding_segments.tsv.gz',TAB/'k36_metadata.tsv',
             RGENE/'public_rnaseq_biology.tsv',RGENE/'salmon_joint_unadjusted_normalized_counts.tsv']
    write(pd.DataFrame([dict(path=p,size=p.stat().st_size,sha256=hash_file(p)) for p in sources]),
          TAB/'me1_predictor_sources.tsv')
    write(pd.concat([d[['id','retained_bp']],f],axis=1),TAB/'me1_predictor_basis.tsv.gz')


def genes(stage,mode='map30'):
    d=read(TAB/'coding_methyl_forms.tsv.gz')
    f=read(TAB/'me1_predictor_basis.tsv.gz')
    assert f[['id','retained_bp']].equals(d[['id','retained_bp']])
    g=pd.concat([d,f.drop(columns=['id','retained_bp'])],axis=1)
    g['ln_bp']=np.log(g.gene_bp)
    g['ln_clean']=np.log(g.retained_bp)
    z=np.log2(1.+g[K36_ALL].to_numpy(dtype='f8'))
    g['k36_ctrl']=z[:,:6].mean(axis=1)
    g['k36_effect']=delta(z)
    for k,idx in [('males',[0,1,2]),('females',[3,4,5]),('drop4',[0,1,2,4,5])]:
        a=np.array(idx)
        g['k36_ctrl_'+k]=z[:,a].mean(axis=1)
        g['k36_effect_'+k]=(z[:,a+6]-z[:,a]).mean(axis=1)
    markers=['early','adult','me1','ac']
    if stage in ['ub','all']:
        markers.append('ub')
    if stage in ['normal','all']:
        markers.append('normal')
    for label in markers:
        counts,s=fixed_data(label)
        q=counts[counts.scope.eq('coding')&counts['mode'].eq(mode)].set_index('id').loc[g.id]
        np.testing.assert_array_equal(q.bp,g.retained_bp)
        h=q[s.key].to_numpy(dtype='f8')
        v=np.log2((h+.5)*1.e9/s[mode].to_numpy(dtype='f8')[None,:]/g.retained_bp.to_numpy()[:,None])
        first=v[:,:len(s)//2].mean(axis=1)
        g[label+'_ctrl']=first
        g[label+'_effect']=delta(v)
        g[label+'_count']=h.mean(axis=1)
        fit=scores(label)['coding_'+mode+'_depth_main'].reindex(g.id)
        g[label+'_fit']=fit[label].to_numpy()
        if label in ['me1','adult','early']:
            if mode=='map30':
                np.testing.assert_allclose(g[label],g[label+'_fit'],equal_nan=True)
            for which,idx in HALVES.items():
                if mode=='map30':
                    np.testing.assert_allclose(delta(v[:,idx]),g[label+'_delta_'+which],atol=1.e-8)
                g[label+'_effect_'+which]=delta(v[:,idx])
                g[label+'_baseline_'+which]=v[:,idx[:2]].mean(axis=1)
    assert g.columns.is_unique
    return g


def build(stage):
    g=genes(stage)
    write(g,TAB/f'me1_gene_{stage}_features.tsv.gz')
    print('expressed',g.expressed.sum(),'long',(g.expressed&g.gene_bp.ge(100000)).sum())
    for tag in ['me1','early','adult','ac','ub','normal']:
        if tag+'_fit' in g:
            print(tag,'eligible genes with fit',g[tag+'_fit'].notna().sum(),flush=True)
    d=read(TAB/f'me1_within_{stage}_data.tsv.gz')
    g0=g[g.gene_bp.ge(100000)]
    assert g0.id.is_unique and set(d.id)==set(g0.id)
    ids=pd.Index(g0.id).get_indexer(d.id)
    np.testing.assert_array_equal(d.expressed,g0.expressed.to_numpy()[ids])
    # Blocks are disjoint subsets of those same coding spans. Even when they do
    # not cover the entire gene the integrated positive signal cannot exceed it.
    weight=d.bp.to_numpy()
    for k in ['GC','CG','hidden','unresolved',*K36_ALL]:
        total=np.bincount(ids,weights=weight*d[k].to_numpy())
        ref=g0[k].to_numpy()*g0.retained_bp.to_numpy()
        assert np.all(total<=ref+1.e-5+np.abs(ref)*1.e-6),k
    print('block and gene coverage agreement',len(d),'blocks checked',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['basis','initial','ub','normal','all'])
    task=a.parse_args().stage
    all_genes() if task=='basis' else build(task)

