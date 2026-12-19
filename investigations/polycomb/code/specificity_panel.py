# investigations/polycomb/code/specificity_panel.py
"""Prepare expression gradients and fixed historical H3K27me3 regions for the H3K36me3 assay check."""
from anchors import *
from regions import genes
from measure import binned_average,get_signal

FOLDER=RET/'specificity'
FOLDER.mkdir(exist_ok=True)
RNADIR=R/'investigations/rna/tables'
CRES=R/'investigations/contacts/results'
PRIMARY_MARKS=['k36me3','k36me2','me3','ac','ub','ring','k4','k27me1','atac']
MARKS_ALL=LIB[LIB.stage.eq('adult')&LIB.mark.isin(PRIMARY_MARKS)]
NAMES=MARKS_ALL.track.to_list()

def attach_rna(d):
    raw=read(CRES/'rna_bin_counts.tsv.gz').set_index(['chrom','start'])
    qc=read(CRES/'rna_bin_libraries.tsv')
    counts=raw[qc['sample'].to_list()]
    total=counts.sum(axis=1)
    t=counts/np.asarray(qc.effective)*1e6
    base=d.copy()
    for label in ['start','center','end']:
        key=pd.MultiIndex.from_arrays([d.chrom,((d[label]-(label=='end'))//25000)*25000])
        base['n_read_'+label]=total.reindex(key).to_numpy()
    key=pd.MultiIndex.from_arrays([d.chrom,d.center//25000*25000])
    c=t.reindex(key).to_numpy()
    assert not np.isnan(c).any()
    base['n_read_max']=base[['n_read_start','n_read_center','n_read_end']].max(axis=1)
    base['rna_ctrl']=c[:,:7].mean(axis=1)
    base['rna_mut']=c[:,7:].mean(axis=1)
    return base

def choose():
    g=genes()
    # Orient equal gene-length intervals in the direction of transcription.
    q=g[g.gene_type.eq('protein_coding')&~g.ambiguous_symbol&(g.end-g.start).between(20000,200000)].copy()
    q=q[clean(q,10000).clean].reset_index(drop=True)
    w=q.assign(start=q.start-10000,end=q.end+10000)
    q['alone']=counts(w,g)==1
    q['single_coding']=counts(w,g[g.gene_type.eq('protein_coding')])==1
    q=q[q.single_coding].copy()
    v=read(RNADIR/'adult_genes.tsv')
    v=v[~v.gene_symbol.duplicated(keep=False)].set_index('gene_symbol')
    b=v.reindex(q.name)
    q['wb_ctrl']=b.mean_denominator.to_numpy()
    q['wb_mut']=b.mean_numerator.to_numpy()
    q['wb_lfc']=b.log2FoldChange.to_numpy()
    te=read(RNADIR/'adult_te_age_sex_adjusted_genes.tsv')
    te=te.set_index('gene_id_unversioned',verify_integrity=True).reindex(q.ensembl)
    q['te_base']=te.baseMean.to_numpy()
    q['te_lfc']=te.log2FoldChange.to_numpy()
    q['landmark']='gene_'+q.ensembl
    q=attach_rna(q)
    q['region']='gene'
    print('coding genes',len(q),'isolated from all genes',q.alone.sum(),'among those high expression',sum(q.alone&q.wb_ctrl.gt(1000)))
    windows=[]
    for j in range(10):
        i=np.where(q.strand=='+',j,9-j)
        l=q.start+(q.end-q.start)*i//10
        r=q.start+(q.end-q.start)*(i+1)//10
        windows.append(q.assign(start=l,end=r,part='body'+str(j+1)))
    for label,offset in [('upstream',-6000),('TSS',0),('end_site',0),('downstream',6000)]:
        forward=q.strand=='+'
        pivot=np.where(forward,q.start,q.end-1)
        if label in ['end_site','downstream']:pivot=np.where(forward,q.end-1,q.start)
        center=pivot+np.where(forward,offset,-offset)
        windows.append(q.assign(start=center-2000,end=center+2001,part=label))
    q=pd.concat(windows,ignore_index=True)
    q['center']=(q.start+q.end-1)//2
    p=read(TAB/'late_reference.tsv.gz')
    a=center_window(p[['chrom','start','end','center','also_P60','active_reference','held']],4001)
    a['landmark']='reference_'+a.index.astype(str)
    a['region']='reference'
    a['part']='center'
    a['alone']=~overlap_mask(a,g)
    a['single_coding']=~overlap_mask(a,g[g.gene_type.eq('protein_coding')])
    for nm in ['normal_ac','epi_ac','epi_ac_mut','P12_ac']:
        a[nm]=overlap_mask(a,bed(PATHS[nm]))
    a=attach_rna(a)
    silent=a.alone&~a.normal_ac&~a.epi_ac&~a.epi_ac_mut
    print('historical H3K27me3',len(a),'no gene and no acetylation',silent.sum(),'counts in overlapping 25 kb bins',
        a.n_read_max[silent].quantile([.1,.25,.5,.75,.9]).to_dict())
    d=pd.concat([q,a],ignore_index=True)
    assert not d.duplicated(['landmark','part']).any()
    assert clean(d).clean.all()
    return d

def profile(d):
    f=d[COLUMNS]
    values=np.zeros((len(f),len(NAMES)),dtype='float32')
    for chrom,indices in f.groupby('chrom',sort=False).indices.items():
        x=f.iloc[indices]
        l=x.start.to_numpy();r=x.end.to_numpy()
        cache=FOLDER/f'profile_{chrom}.npz'
        if cache.exists():
            with np.load(cache,allow_pickle=False) as z:
                assert np.array_equal(z['start'],l) and np.array_equal(z['end'],r) and np.array_equal(z['names'],NAMES)
                values[indices,:]=z['values']
        else:
            for j,name in enumerate(NAMES):
                sig=get_signal(chrom,name)
                values[indices,j]=binned_average(sig,l,r)
            np.savez_compressed(cache,start=l,end=r,names=NAMES,values=values[indices])
        print(chrom,len(indices),'profile regions verified',hash_file(cache))
    assert np.isfinite(values).all() and values.min()>=0
    z=pd.concat([d.reset_index(drop=True),pd.DataFrame(values,columns=NAMES)],axis=1)
    base=read(TAB/'late_reference.tsv.gz')
    y=z[z.region=='reference']
    cols=tracknames('me3','ctrl')+tracknames('me3','mut')
    np.testing.assert_array_equal(y.center,base.center)
    np.testing.assert_allclose(y[cols],base[cols],rtol=2.e-6,atol=1.e-7)
    z.to_parquet(FOLDER/'regions.parquet',index=False,compression='zstd')
    print('complete',len(z),'regions',hash_file(FOLDER/'regions.parquet'))

def main():
    x=choose()
    profile(x)
if __name__=='__main__':main()
