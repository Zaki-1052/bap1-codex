#!/usr/bin/env python
# research/investigations/rna/verify_salmon_library_identity.py
"""Check full public Salmon profiles against historical adult identity and RNA sex."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args();t=a.tables
meta=pd.read_table(t/"public_rnaseq_biology.tsv")
annotation=pd.read_table(t/"gencode_vM10_genes_bed_coordinates.tsv")
ygenes=["Kdm5d","Eif2s3y","Uty","Ddx3y"]
unique_ann=annotation[~annotation.gene_symbol.duplicated(keep=False)].set_index("gene_symbol")
check=[]
for stage in ("p12","adult"):
    q=pd.read_table(t/f"salmon_{stage}_unadjusted_normalized_counts.tsv").set_index("gene_id")
    m=meta[meta.stage==stage]
    assert set(m.accession)==set(q.columns)
    y=q.reindex(unique_ann.loc[ygenes,"gene_id"])
    xist=q.reindex([unique_ann.at["Xist","gene_id"]])
    med=y.median(axis=0)
    for row in m.itertuples():
        # Preserve the initial Y-median check. Kdm5d and Uty have X-linked
        # paralogs and Salmon assigns some ambiguous fragments to them
        # in female libraries. The independent Xist and two discriminating
        # Y genes are therefore used jointly for the final RNA QC.
        initial_sex="male" if med[row.accession]>=20 else "female"
        xist_value=xist.iloc[0][row.accession]
        discriminating_y=y.iloc[[ygenes.index("Eif2s3y"),ygenes.index("Ddx3y")]][row.accession]
        if discriminating_y.min()>=20 and xist_value<1000:
            sex="male"
        elif discriminating_y.max()<20 and xist_value>=1000:
            sex="female"
        else:
            sex="ambiguous"
        record=dict(accession=row.accession,public_name=row.public_name,stage=stage,
            metadata_sex=row.sex,rna_inferred_sex=sex,initial_Y_median_class=initial_sex,
            initial_Y_median_concordant=row.sex==initial_sex,median_Y_threshold=20,
            median_Y_normalized_count=med[row.accession],
            Xist_normalized_count=xist_value,sex_concordant=row.sex==sex)
        for gene in ygenes:record[gene]=q.loc[unique_ann.at[gene,"gene_id"],row.accession]
        check.append(record)
pd.DataFrame(check).to_csv(t/"public_salmon_rna_sex_checks.tsv",sep="\t",index=False)

# Adult workbook vs independent public quantification, stable-ID mapping.
w=pd.read_table(t/"adult_genes.tsv")
cross=pd.read_table(t/"workbook_gene_label_annotation_updated_symbols.tsv").set_index("original_workbook_label")
w["gene_id"]=cross.vM10_gene_id.reindex(w.gene_symbol).to_numpy()
w=w.dropna(subset=["gene_id"])
w=w[~w.gene_id.duplicated(keep=False)].set_index("gene_id")
q=pd.read_table(t/"salmon_adult_unadjusted_normalized_counts.tsv").set_index("gene_id")
known=pd.read_table(t/"adult_workbook_te_library_matches.tsv")
rows=[]
for group in ("ctrl","mut"):
    historical=known[known.genotype==group].sort_values("workbook_sample")
    old_cols=historical.workbook_sample.to_list()
    new_cols=historical.accession.to_list()
    genes=w.index.intersection(q.index)
    x=w.loc[genes,old_cols]
    y=q.loc[genes,new_cols]
    include=(x.mean(axis=1)>50)&(y.mean(axis=1)>50)
    x=np.log2(x.loc[include]+1)
    y=np.log2(y.loc[include]+1)
    x=x.sub(x.mean(axis=1),axis=0)
    y=y.sub(y.mean(axis=1),axis=0)
    corr=np.corrcoef(x.to_numpy().T,y.to_numpy().T)[:len(old_cols),len(old_cols):]
    pd.DataFrame(corr,index=old_cols,columns=new_cols).rename_axis("workbook_sample").to_csv(
        t/f"adult_workbook_salmon_{group}_fingerprint_correlations.tsv",sep="	")
    for i,old in enumerate(old_cols):
        ranked=np.argsort(corr[i])[::-1]
        j=ranked[0]
        rows.append(dict(condition=group,workbook_sample=old,top_accession=new_cols[j],
                         expected_accession=historical.accession.iloc[i],n_genes=int(include.sum()),
                         correlation=corr[i,j],second_best=corr[i,ranked[1]],
                         mutual_best=np.argmax(corr[:,j])==i,
                         matches_known=historical.accession.iloc[i]==new_cols[j]))
pd.DataFrame(rows).to_csv(t/"adult_workbook_salmon_library_matches.tsv",sep="	",index=False)
