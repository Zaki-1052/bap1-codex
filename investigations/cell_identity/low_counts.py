# investigations/cell_identity/low_counts.py
"""Check low-abundance marker panels before any gene-level Salmon count filter."""
from panels import *
info=pd.read_table(OUT/'gene_context.tsv.gz',index_col='gene')
meta=pd.read_table(RNA/'public_rnaseq_biology.tsv').set_index('accession')
meta['stratum']=meta[['sex','age_days','birth_date','collection_date']].astype(str).agg('/'.join,axis=1)
data=pd.read_table(RNA/'salmon_all_estimated_gene_fragments.tsv',index_col='gene_id')
assert set(data.columns)==set(meta.index)
tpm=pd.read_table(RNA/'salmon_all_gene_tpm.tsv',index_col='gene_id')
assert np.allclose(tpm.sum(),1e6)
six=info.loc[info.det_UBC.ge(350)&info.frac_UBC.ge(.45)]
majority=info.loc[info.det_UBC.ge(20)&info.frac_UBC.gt(.50)&info.biotype.eq('protein_coding')]
strong=info.loc[info.det_UBC.ge(20)&info.frac_UBC.gt(.50)&info.biotype.eq('protein_coding')&info.gene_id.isin(data.index)]
assert not set(majority.index)-set(strong.index)
rows=[];values=[]
for age,g in meta.groupby('stage'):
    for label,m in [('six',six),('above_half',strong)]:
        z=data.loc[m.gene_id,g.index]
        abundance=tpm.loc[m.gene_id,g.index]
        q=m[['frac_UBC','frac_Granule']].copy()
        q['ctrl_raw']=z.loc[:,g.condition.eq('ctrl')].sum(axis=1).to_numpy()
        q['mut_raw']=z.loc[:,g.condition.eq('mut')].sum(axis=1).to_numpy()
        print(age,label,q.round(2).to_string())
        for mode,y in [('log_CPM',np.log2(1e6*z.sum(axis=0)/data[g.index].sum(axis=0)+.01)),
                       ('log_TPM',np.log2(abundance.sum(axis=0)+.01))]:
            rows.append(dict(stage=age,panel=label,n=len(z),metric=mode,**score_model(y.to_numpy(),g,True)))
            values.append(g.reset_index().assign(panel=label,metric=mode,value=y.to_numpy(),
                       aggregate_fragments=z.sum(axis=0).to_numpy(),aggregate_tpm=abundance.sum(axis=0).to_numpy()))
save(pd.DataFrame(rows),'unfiltered_effects.tsv')
save(pd.concat(values),'unfiltered_scores.tsv')
print(pd.DataFrame(rows).round(3).to_string(index=False))
