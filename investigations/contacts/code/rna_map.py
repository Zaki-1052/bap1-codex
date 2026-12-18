# investigations/contacts/code/rna_map.py
"""Measure local, nearby and gene-associated nuclear RNA opening a separate evidence channel."""
from common import *
from age_rna import RDIR
from axes import cohort
from axis_table import ABCREF
from count_rna import LIBS
from prepare import transcript_starts
from scipy.stats import spearmanr
import pyarrow as pa
import bioframe as bf

pa.set_cpu_count(1);pa.set_io_thread_count(1)
COORD=['chrom','start','end']

def coverage(d):
    tab=pd.read_csv(OUT/'rna_bin_logcpm.tsv.gz',sep='\t')
    assert np.array_equal(d[COORD].to_numpy(),tab[COORD].to_numpy())
    lib=pd.read_csv(OUT/'rna_bin_libraries.tsv',sep='\t')
    assert lib['sample'].to_list()==LIBS
    raw=pd.read_csv(OUT/'rna_bin_counts.tsv.gz',sep='\t')
    a=d[COORD].merge(raw,on=COORD,how='left',validate='one_to_one')[LIBS].to_numpy()
    v=a*1e6/lib.effective.to_numpy()[None,:]
    assert np.array_equal(a.sum(axis=1),tab.counts.to_numpy())
    results={'cov_count':a.sum(axis=1),'cov_mean':tab.avg,'cov_change':tab.difference,'cov_var':np.log1p(tab.variance),
             'cov_log':np.log2(v.mean(axis=1)+.1),'cov_logfold':np.log2((v[:,7:].mean(axis=1)+.1)/(v[:,:7].mean(axis=1)+.1)),
             'cov_nonzero':(a>0).sum(axis=1)}
    # Quantify broader RNA neighborhoods, excluding the focal 25-kb bin.
    for radius in [100_000,500_000]:
        values=np.zeros_like(v)
        for chrom,g in d.groupby('chrom',sort=False):
            pos=g.start.to_numpy()
            assert (np.diff(pos)>0).all()
            lo=pos.searchsorted(pos-radius)
            hi=pos.searchsorted(pos+radius,side='right')
            n=hi-lo-1
            src=v[g.index]
            cum=np.vstack([np.zeros(14),src.cumsum(axis=0)])
            values[g.index]=np.maximum(0.,(cum[hi]-cum[lo]-src)/np.maximum(n,1)[:,None])
        y=np.log2(values+.1)
        pre=f'near_{radius//1000}'
        results[pre+'_mean']=y.mean(axis=1)
        results[pre+'_change']=y[:,7:].mean(axis=1)-y[:,:7].mean(axis=1)
        results[pre+'_interaction']=results[pre+'_change']*results[pre+'_mean']
    print('RNA bin counts',pd.Series(results['cov_count']).quantile([0,.1,.25,.5,.75,.9,1]).to_dict())
    return pd.DataFrame(results)

def annotations():
    te=pd.read_csv(RDIR/'adult_te_age_sex_adjusted_genes.tsv',sep='\t')
    te=te.loc[te.chrom.isin(AUTOS)&te.log2FoldChange.notna()].copy()
    te['tss']=np.where(te.strand.eq('+'),te.start,te.end-1)
    te=te.rename(columns={'gene_id_unversioned':'ensembl','baseMean':'expression','log2FoldChange':'effect'})
    wb=pd.read_parquet(CACHE/'annotated_genes.parquet',use_threads=False)
    age=pd.read_csv(RDIR/'young_vs_adult_ctrl_genes.tsv',sep='\t').rename(columns={'gene_symbol':'name','log2FoldChange':'young_vs_adult'})
    wb=wb[wb.unambiguous&wb.gene_type.eq('protein_coding')].merge(age[['name','young_vs_adult']],on='name',how='left',validate='one_to_one')
    wb['tss']=np.where(wb.strand.eq('+'),wb.start,wb.end-1)
    wb=wb.rename(columns={'Ensembl_ID':'ensembl','adult_mean':'expression','adult_lfc':'effect'})
    young=wb.loc[wb.P13_lfc.notna(),COORD+['ensembl','P13_lfc','P13_mean','tss']].rename(columns={'P13_lfc':'effect','P13_mean':'expression'})
    dev=wb.loc[wb.young_vs_adult.notna(),COORD+['ensembl','young_vs_adult','expression','tss']].copy()
    dev['effect']=-dev.young_vs_adult
    return {'te':te,'wb':wb[wb.effect.notna()].copy(),'p12':young,'dev':dev[dev.expression.notna()].copy()}

def gene_scores(d,genes,label):
    v=genes[COORD+['ensembl','effect','expression','tss']].copy().reset_index(drop=True)
    assert v.ensembl.is_unique
    v['strength']=np.log1p(v.expression)
    v['change']=v.effect*v.expression/(v.expression+20)
    windows=d[COORD].assign(idx=np.arange(len(d)))
    ov=bf.overlap(windows,v,how='inner',return_overlap=True)
    ov['bp']=ov.overlap_end-ov.overlap_start
    ov['rna']=ov.strength_*ov.bp
    ov['drna']=ov.change_*ov.bp
    ov['mass']=ov.drna*ov.strength_
    g=ov.groupby('idx').agg(n=('strength_','size'),den=('bp','sum'),exp=('rna','sum'),
                       delta=('drna','sum'),mass=('mass','sum')).reindex(d.index).fillna(0.)
    for k in ['exp','delta','mass']: g[k]/=g.den.clip(lower=1)
    g['den']/=25000
    best=ov.sort_values(['idx','strength_'],ascending=[True,False]).drop_duplicates('idx').set_index('idx')
    g['raw']=best.effect_.reindex(d.index).fillna(0.)
    g['best']=best.change_.reindex(d.index).fillna(0.)
    # The nearest mapped TSS is an alternative assignment. The distance is explicit.
    for chrom,idx in d.groupby('chrom',sort=False).indices.items():
        m=v[v.chrom.eq(chrom)].sort_values('tss').reset_index(drop=True)
        mid=d.start.to_numpy()[idx]+12500
        t=m.tss.to_numpy()
        j=t.searchsorted(mid)
        a=np.maximum(j-1,0);b=np.minimum(j,len(t)-1)
        ix=np.where(np.abs(t[a]-mid)<=np.abs(t[b]-mid),a,b)
        dist=np.abs(t[ix]-mid)
        for k,data in [('distance',np.log1p(dist)),('nearest',m.change.to_numpy()[ix]),
                       ('nearExp',m.strength.to_numpy()[ix]),('weighted',m.change.to_numpy()[ix]/(1+dist/50000))]:
            g.loc[idx,k]=data
    assert g.notna().all().all()
    g.columns=[f'{label}_{k}' for k in g.columns]
    return g

def main():
    info()
    d=cohort()
    parts=[d[COORD],coverage(d)]
    maps=annotations()
    for label,v in maps.items():
        print(label,'genes',len(v))
        parts.append(gene_scores(d,v,label))
    a=pd.concat(parts,axis=1)
    assert not a.columns.duplicated().any()
    genes=pd.read_csv(ABCREF/'genes.tsv.gz',sep='\t')
    coding=genes.loc[genes.gene_type=='protein_coding'].copy()
    _,allgenes=transcript_starts()
    print('GENCODE M25 universe',len(allgenes),'coding',len(coding))
    assert len(allgenes)>2*len(coding)
    for name,x in [('all',allgenes),('coding',coding)]:
        for kb in [0,25,50,100]:
            padding=kb*1000
            v=x.assign(start=(x.start-padding).clip(lower=0),end=x.end+padding)
            a[f'clear_{name}_{kb}']=clear(d,v)
    # Keep only bins wholly within one protein-coding locus, with no partial
    # overlap of another coding gene, to compare positions within genes.
    r=bf.overlap(d[COORD].assign(idx=d.index),coding[COORD+['ensembl','name','strand','tss']],how='inner')
    unique=r[~r.idx.duplicated(False)&(r.start>=r.start_)&(r.end<=r.end_)].copy()
    unique['proportion']=np.abs(unique.start+12500-unique.tss_)/(unique.end_-unique.start_)
    a['single']=unique.set_index('idx').ensembl_
    a['position']=unique.set_index('idx').proportion
    print('Within gene',len(unique),unique.ensembl_.nunique())
    print('Intergenic',a.filter(regex='^clear_').sum().to_dict())
    # RNA bin/TE and workbook agreement can only check directional consistency.
    stats=[]
    for k in ['te','wb']:
        for depth in [0,100,500]:
            good=a[k+'_den'].eq(1)&a[k+'_n'].eq(1)&a.cov_count.ge(depth)
            s=a.loc[good]
            stats.append([k,depth,len(s),spearmanr(s.cov_change,s[k+'_raw']).statistic,
                          spearmanr(s.cov_logfold,s[k+'_best']).statistic])
    t=pd.DataFrame(stats,columns=['annotation','count_threshold','bins','rho_tmm_vs_fold','rho_means_vs_shrunken'])
    print(t.to_string(index=False));tsv(t,'rna_gene_agreement.tsv')
    a.to_parquet(CACHE/'rna25.parquet',index=False)
    file_index([RDIR/'adult_te_age_sex_adjusted_genes.tsv',RDIR/'young_vs_adult_ctrl_genes.tsv',
                ABCREF/'genes.tsv.gz',OUT/'rna_bin_logcpm.tsv.gz'],'rna_annotation_files.tsv')
if __name__=='__main__': main()
