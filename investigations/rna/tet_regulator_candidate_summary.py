#!/usr/bin/env python
# research/investigations/rna/tet_regulator_candidate_summary.py
"""Extract candidate cofactor/recruitment RNA measurements without selection by significance."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
targets=pd.read_table(a.tables/"tet_regulator_candidates.tsv")
sources=["adult","adult_te","adult_te_age_sex_adjusted","p12_tads","p12_early_modality",
         "p12_tads_sex_age_provisional_match_released_subset",
         "p12_early_modality_sex_adjusted_released_subset",
         "salmon_p12_original_only_unadjusted","salmon_p12_original_only_adjusted","salmon_p12_unadjusted","salmon_p12_adjusted","salmon_adult_unadjusted","salmon_adult_adjusted"]
rows=[]
for source in sources:
    path=a.tables/f"{source}_genes.tsv"
    if not path.exists():continue
    df=pd.read_table(path).drop_duplicates("gene_symbol",keep=False)
    subset=targets.merge(df[["gene_symbol","baseMean","log2FoldChange","lfcSE","pvalue","padj"]],on="gene_symbol",how="left")
    subset["ci95_low"]=subset.log2FoldChange-1.95996398454*subset.lfcSE
    subset["ci95_high"]=subset.log2FoldChange+1.95996398454*subset.lfcSE
    subset["source"]=source
    rows.append(subset)
pd.concat(rows,ignore_index=True).to_csv(a.tables/"tet_regulator_candidate_effects.tsv",sep="	",index=False)
