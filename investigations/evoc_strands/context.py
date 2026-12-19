# investigations/evoc_strands/context.py
"""Additional sequence and gene orientations on the frozen panel, independent of DNA genotype."""
from verify import *
import pysam
from grid import pref
import bioframe as bf

BIO=R/'reviews/strand_biology'
RNA=R/'investigations/rna/tables'


def annotated():
    data,_=em.panel()
    mapped=data[['chrom','pos0']].rename(columns={'pos0':'start'})
    mapped=mapped.assign(end=mapped.start+2,idx=data.index.values)
    ref=OUT/'genes.tsv.gz'
    genes=read(ref)
    m10=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    counts=read(RNA/'salmon_adult_adjusted_normalized_counts.tsv').set_index('gene_id')
    meta=read(RNA/'public_rnaseq_samples.tsv')
    ctrl=meta[(meta.stage=='adult')&(meta.group=='ctrl')].accession
    assert len(ctrl)==7 and set(ctrl)<=set(counts.columns)
    m10['control']=counts[ctrl].mean(1).reindex(m10.gene_id).values
    same=m10.rename(columns={'gene_id_unversioned':'ensembl','start':'s10','end':'e10','strand':'strand10','chrom':'chr10'})
    record=genes.merge(same[['ensembl','chr10','s10','e10','strand10','control']],on='ensembl',how='left',validate='many_to_one')
    # A locus with a single overlapping gene even among noncoding annotations,
    # inside the same protein-coding gene in the actual RNA annotation.
    match=bf.overlap(mapped,record,how='inner',suffixes=('','_gene'))
    # bioframe adds the right suffix to every column, even unique names.
    attrs=['strand10','chr10','s10','e10','strand','gene_type','control','ensembl']
    assert set(v+'_gene' for v in attrs)<=set(match)
    match=match.rename(columns={v+'_gene':v for v in attrs})
    onehit=match[~match.idx.duplicated(keep=False)].copy()
    known=onehit[(onehit.strand10==onehit.strand)&(onehit.chr10==onehit.chrom)&
                 (onehit.start>=onehit.s10+1000)&(onehit.end<=onehit.e10-1000)&
                 (onehit.start>=onehit.start_gene+1000)&(onehit.end<=onehit.end_gene-1000)&
                 (onehit.gene_type=='protein_coding')&onehit.control.notna()]
    assert known.idx.is_unique and known.strand.isin(['+','-']).all()
    a=mapped.merge(known[['idx','strand','ensembl','control']],on='idx',how='left',validate='one_to_one')
    assert len(a)==len(data) and (a.idx.to_numpy()==data.index).all()
    a['coding']=np.where(a.strand.eq('+'),1,np.where(a.strand.eq('-'),-1,0))
    a['intergenic']=~overlap_mask(a.assign(start=a.start-10000,end=a.end+10000),genes)
    assert not (a.intergenic&a.strand.notna()).any()
    a['group']=np.select([a.control>=100,a.control<10,a.intergenic,a.control.notna()],
                          ['expressed','low_counts','intergenic','intermediate'],'other')
    print('geneframe',a.groupby('group').size(),flush=True)
    a['neighbor']=0
    a['count200']=0
    a['skew']=0
    words,comp,_,_=pref.load()
    with pysam.FastaFile(str(FA)) as fa:
        for c,q in a.groupby('chrom',sort=False):
            pos=q.start.values
            seq=fa.fetch(c).upper().encode()
            arr=np.frombuffer(seq,dtype='u1')
            sites=np.flatnonzero((arr[:-1]==67)&(arr[1:]==71))
            ix=sites.searchsorted(pos)
            assert min(ix)>0 and max(ix)+1<len(sites)
            np.testing.assert_array_equal(sites[ix],pos)
            left=pos-sites[ix-1]
            right=sites[ix+1]-pos
            sign=np.where(left<right,-left,np.where(left>right,right,0))
            a.loc[q.index,'neighbor']=sign
            a.loc[q.index,'count200']=sites.searchsorted(pos+101)-sites.searchsorted(pos-100)-1
            seqs=[seq[j-100:j-3]+seq[j+5:j+102] for j in pos]
            assert all(len(s)==194 for s in seqs)
            a.loc[q.index,'skew']=[s.count(b'C')-s.count(b'G') for s in seqs]
            for i,j,h in zip(pos[:90],sign[:90],q.index[:90]):
                assert seq[i-3:i+5].decode()==words[data.code.iat[h]]
                assert seq[i+j:i+j+2]==b'CG'
    a['word']=np.asarray(words)[data.code]
    print(a.groupby('group').agg({'neighbor':'size','ensembl':'nunique'}))
    a.to_parquet(OUTPUT/'context.parquet',index=False,compression='zstd')
    pd.testing.assert_frame_equal(a,pd.read_parquet(OUTPUT/'context.parquet',use_threads=False))
    return a


def profiles():
    q=read(BIO/'tet_panel.tsv').set_index('hexamer')
    rates=read(BIO/'rates/expanded_nonCGI.tsv').set_index('hexamer').loc[q.index]
    d1=read(BIO/'dnmt1.tsv').set_index('hexamer').loc[q.index]
    a=read(BIO/'balanced/dnmt3a.tsv').set_index('word').loc[q.index]
    words,rc,_,_=pref.load()
    assert len(q)==256 and q.index.is_unique
    assert q.rc.equals(a.rc) and q.rc.equals(d1.rc) and q.rc.equals(rates.rc)
    for j,r in q.iterrows():
        assert r.rc==pref.rc(j)
        assert r.mcgw==int(j[1] in 'AC' and j[4] in 'AT')
    aux=pd.DataFrame(index=q.index)
    for label,p in [('T3_loss',rates.WGBS_pp_per_h),('T3_ace',rates.ACE_pp_per_h),('T3_listing',q.loss_pp_per_h)]:
        aux[label]=(p-p.mean())/p.std(ddof=0)
    aux['D1_HM']=d1.log_z_HM
    aux['D1_OH']=d1.log_z_OH
    aux['D1_UM']=d1.log_z_UM
    aux['A2']=a.z
    assert np.isfinite(aux.to_numpy()).all()
    np.testing.assert_allclose(aux.std(ddof=0),1.,atol=1.e-7)
    levels=aux.loc[[s[1:7] for s in words]].values
    out=pd.DataFrame(levels-levels[rc],columns=aux.columns)
    for key,target in [('D1_HM',d1.d_log_z_HM),('A2',a.difference_z)]:
        np.testing.assert_allclose(out[key],target.loc[[s[1:7] for s in words]],atol=1.e-7)
    out['word']=words
    out['tet_core']=q.mcgw_minus_rc.loc[[s[1:7] for s in words]].values
    out['code']=np.arange(len(words))
    write(out,OUTPUT/'alternative_profiles.tsv')
    return out


if __name__=='__main__':
    for f in [BIO/'tet_panel.tsv',BIO/'rates/expanded_nonCGI.tsv',BIO/'dnmt1.tsv',BIO/'balanced/dnmt3a.tsv',
              OUT/'genes.tsv.gz',RNA/'gencode_vM10_genes_bed_coordinates.tsv',RNA/'salmon_adult_adjusted_normalized_counts.tsv',
              RNA/'public_rnaseq_samples.tsv',FA]:
        print(str(f),hash_file(f),flush=True)
    print(profiles().head(),flush=True)
    annotated()
