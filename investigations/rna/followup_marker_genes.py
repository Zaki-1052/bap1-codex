#!/usr/bin/env python
# research/investigations/rna/followup_marker_genes.py
"""Post-hoc checks on the Eomes signal, lobule markers, and deletion ratio."""
import argparse
from pathlib import Path
import pandas as pd
from scipy.stats import pearsonr, spearmanr

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
groups={
    "ubc_lineage_and_subtype":["Eomes","Lmx1a","Kirrel3","Grm1","Plcb4","Calb2","Plcb1","Hcrtr2","Trpc3","Gria2"],
    "granule_regional":["Rasgrf1","Gprin3","Galntl6","Chrm3","Nr4a2","Ebf1"],
    "bergmann_regional":["Wif1"],
}
sources=["adult","adult_te","adult_te_age_sex_adjusted","p12_tads","p12_early_modality",
         "salmon_p12_original_only_unadjusted","salmon_p12_original_only_adjusted","salmon_p12_unadjusted","salmon_p12_adjusted","salmon_adult_unadjusted","salmon_adult_adjusted"]
rows=[]
for source in sources:
    path=a.tables/f"{source}_genes.tsv"
    if not path.exists():continue
    df=pd.read_table(path)
    df=df[~df.gene_symbol.duplicated(keep=False)].set_index("gene_symbol")
    for group,genes in groups.items():
        sub=df.reindex(genes).reset_index()
        sub=sub[["gene_symbol","baseMean","log2FoldChange","lfcSE","pvalue","padj"]]
        sub["source"]=source
        sub["marker_group"]=group
        rows.append(sub)
pd.concat(rows,ignore_index=True).to_csv(a.tables/"followup_ubc_regional_gene_effects.tsv",sep="\t",index=False)

scores=pd.read_table(a.tables/"cell_marker_scores_per_sample.tsv")
deletion=pd.read_table(a.tables/"bap1_deletion_per_library.tsv")
m=scores[(scores.source=="adult_te") & (scores.condition=="mut")].merge(
    deletion,left_on="public_name",right_on="sample",validate="m:1")
correlations=[]
for panel in ["non_target_broad","granule_lineage","granule_mature",
              "non_target_minus_granule_lineage","non_target_minus_granule_mature","ubc"]:
    x=m[m.panel==panel]
    assert len(x)==7
    for method in (pearsonr,spearmanr):
        fit=method(x.score,x.floxed_vs_other_depth)
        correlations.append({"panel":panel,"n_mut":len(x),"method":method.__name__,
                             "correlation":fit.statistic,"pvalue":fit.pvalue})
pd.DataFrame(correlations).to_csv(a.tables/"within_mutant_marker_deletion_ratio.tsv",sep="\t",index=False)
