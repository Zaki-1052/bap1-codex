#!/usr/bin/env python
# research/investigations/rna/audit_release_coverage.py
"""Audit adult workbook release coverage against the separate full RNA count analysis."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args();t=a.tables
te=pd.read_table(t/"adult_te_genes.tsv")
adult=pd.read_table(t/"adult_genes.tsv")
cross=pd.read_table(t/"workbook_gene_label_annotation_updated_symbols.tsv")
matched=adult[["gene_symbol"]].merge(cross,left_on="gene_symbol",right_on="original_workbook_label")
ids=matched.vM10_gene_id.dropna()
te["represented_in_release_mapped_id"]=te.gene_id.isin(ids)
audit=[]
for coding in ("all_modeled","protein_coding_modeled"):
    for threshold in (0,10,50,100,500,1000):
        selected=te.baseMean.notna()&te.baseMean.ge(threshold)
        if coding.startswith("protein"):selected&=te.biotype.eq("protein_coding")
        n=int(selected.sum())
        missing=int((selected&~te.represented_in_release_mapped_id).sum())
        audit.append(dict(feature_set=coding,min_te_baseMean=threshold,n=n,missing_from_release=missing,missing_fraction=missing/n))
pd.DataFrame(audit).to_csv(t/"adult_workbook_release_coverage.tsv",sep="	",index=False)
k=["gene_symbol","gene_id","gene_id_unversioned","chrom","biotype","baseMean","log2FoldChange","padj"]
te.loc[te.baseMean.ge(100)&~te.represented_in_release_mapped_id,k].sort_values("baseMean",ascending=False).to_csv(
 t/"adult_workbook_high_expression_missing_genes.tsv",sep="	",index=False)
