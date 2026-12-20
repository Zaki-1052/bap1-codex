# investigations/gene_contacts/code/states.py
"""Companion measurements on the intragenic grid. Keep RNA and DNA support explicit."""
from inputs import ROOT,WORK,TARGET,D,TRACK,AUTOS,save,read,note
import pandas as pd
import numpy as np
from scipy.stats import rankdata

RNA=ROOT/'investigations/rna/tables'


def transcripts(d):
    g=read(D/'genes_chemistry.parquet').set_index('row_id').loc[d.gene].reset_index(drop=True)
    a=read(ROOT/'results/core/genes.tsv.gz').set_index('gene_id').loc[g.gene_id].reset_index()
    assert (g.chrom==d.chrom).all() and (g.start<=d.start).all() and (d.start+5000<=g.end).all()
    assert (g.isolated&g.clean_v2).all() and (a.start==g.start).all() and (g.end==a.end).all()
    r=read(RNA/'salmon_adult_adjusted_genes.tsv').set_index('gene_id_unversioned')
    assert r.index.is_unique
    r=r.reindex(a.ensembl).reset_index(drop=True)
    # Check the vM10 versus vM25 comparison, including version changes.
    fraction=(np.minimum(a.end,r.end)-np.maximum(a.start,r.start))/np.maximum(a.end-a.start,r.end-r.start)
    ok=(fraction>=.8)&(a.chrom==r.chrom)&(a.strand==r.strand)&r.biotype.eq('protein_coding')
    libs=read(RNA/'public_rnaseq_biology.tsv')
    controls=libs.query("stage=='adult' and condition=='ctrl'").accession.tolist()
    assert len(controls)==7
    values=read(RNA/'salmon_all_gene_tpm.tsv').set_index('gene_id')
    tpm=values[controls].mean(axis=1).reindex(r.gene_id).to_numpy()
    length=g.end-g.start
    pos=abs(d.start+2500-a.tss)
    return pd.DataFrame(dict(gene_id=g.gene_id,name=g.name,ar_tpm=np.where(ok,np.log2(1+tpm),np.nan),
        ar_lfc=r.log2FoldChange.where(ok&r.in_model.eq(True)),rna_exact=ok&r.gene_id.eq(g.gene_id),
        log_length=np.log(length),log_tss=np.log(pos),position=pos/length,log_end=np.log(length-pos),
        strand=a.strand.eq('+'),log_n=np.log(d.n)))


def chromatin(d):
    meta=read(ROOT/'manifests/chromatin_tracks.tsv')
    use=meta.mark.isin(['ub','ac','atac','me3','z','k36me2','ring'])&meta.stage.isin(['adult','P12'])
    meta=meta[(meta.role=='primary')&use&~(meta.mark.eq('atac')&meta.replicate.eq(1))].copy()
    meta['signal']=meta.stage+'_'+meta.mark
    assert meta.groupby(['signal','condition']).size().unstack().nunique(axis=1).eq(1).all()
    print('Tracks\n',meta.groupby(['signal','condition']).size().unstack(),flush=True)
    cols=meta.track.tolist()
    parts=[]
    for c in AUTOS:
        f=note(WORK/'retained/regions/tiles'/f'{c}.parquet')
        grid=pd.read_parquet(f,columns=['chrom','start','end','nref']+cols,use_threads=False)
        b=d.loc[d.chrom==c]
        assert (grid.chrom==c).all() and np.array_equal(grid.start,np.arange(len(grid))*1000)
        ix=(b.start.to_numpy()//1000)[:,None]+np.arange(5)
        assert np.array_equal(grid.end.to_numpy()[ix[:,-1]],b.start+5000)
        measures=grid[['nref']+cols].to_numpy('f8')[ix]
        x=measures.mean(axis=1)
        x[:,0]*=5
        assert np.isfinite(x).all() and np.min(x)>=0
        parts.append(pd.DataFrame(x,index=b.index,columns=['nref']+cols))
    q=pd.concat(parts).sort_index()
    assert q.index.equals(d.index)
    result={'nref_log':np.log(q.nref),'common_ratio':d.n/q.nref}
    for key,g in meta.groupby('signal'):
        c,m=[q[g.loc[g.condition.eq(gt),'track']].rank(pct=True).mean(axis=1)
             for gt in ('ctrl','mut')]
        result['c_'+key]=100*c
        result['d_'+key]=100*(m-c)
    return pd.DataFrame(result)


def contextual(d):
    keys=['adult_ctrl','P13_ctrl','adult_change','P13_change','cov_mean','cov_change','near_100_mean',
          'near_100_change','near_500_mean','near_500_change','p12_exp','p12_delta']
    old=read(D/'regional.parquet')
    # Use only unmasked 25 kb zones. For windows in gaps, do not replace missing signals.
    m=old.loc[old.valid,['chrom','start',*keys]]
    k=pd.DataFrame({'chrom':d.chrom,'start':d.start//25000*25000})
    s=k.merge(m,on=['chrom','start'],how='left',validate='many_to_one')
    assert s[k.columns].equals(k)
    o=s[['adult_ctrl','P13_ctrl','adult_change','P13_change','p12_exp','p12_delta']].copy()
    for f in ['cov','near_100','near_500']:
        o[f+'_c']=s[f+'_mean']-.5*s[f+'_change']
        o[f+'_d']=s[f+'_change']
    return o


def main():
    d=read(TARGET/'grid.parquet')
    s=pd.concat([d[['gene','start','chrom']],transcripts(d),chromatin(d),contextual(d)],axis=1)
    assert not s.columns.duplicated().any()
    out=TARGET/'states.parquet'
    save(s,out.name)
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_states.tsv')
    print(s.notna().sum().to_string())
    print('Complete',s.notna().all(axis=1).sum(),flush=True)


if __name__=='__main__':
    main()
