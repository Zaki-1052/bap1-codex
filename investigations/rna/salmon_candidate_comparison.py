#!/usr/bin/env python
# research/investigations/rna/salmon_candidate_comparison.py
"""Compare independent RNA quantifications at candidate and global gene levels."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
t=a.tables
targets=pd.read_table(t/"candidate_gene_list.tsv").gene_symbol.to_list()
sources=[
 ("adult", "adult_workbook"),
 ("adult_te","adult_te"),
 ("adult_te_age_sex_adjusted","adult_te_adjusted"),
 ("p12_tads","early_workbook"),
 ("p12_early_modality","early_alternate"),
 ("p12_tads_sex_age_provisional_match_released_subset","early_workbook_adjusted"),
 ("salmon_p12_original_only_unadjusted","early_salmon_original_only"),
 ("salmon_p12_original_only_adjusted","early_salmon_original_only_adjusted"),
 ("salmon_p12_no_largest_adjusted","early_salmon_no_largest_adjusted"),
 ("salmon_p12_unadjusted","early_salmon"),
 ("salmon_p12_adjusted","early_salmon_adjusted"),
 ("salmon_adult_unadjusted","adult_salmon"),
 ("salmon_adult_adjusted","adult_salmon_adjusted"),
 ("salmon_joint_unadjusted_genotype_age_interaction","salmon_interaction"),
 ("salmon_joint_adjusted_genotype_age_interaction","salmon_interaction_adjusted"),
 ("salmon_joint_adjusted_common_genotype","salmon_common_genotype_adjusted"),
]
comparison=[]
all_data={}
id_data={}
crosswalk=pd.read_table(t/"workbook_gene_label_annotation_updated_symbols.tsv").set_index("original_workbook_label")
for filename,label in sources:
    path=t/f"{filename}_genes.tsv"
    # Joint interaction outputs have no extra _genes in their names.
    if filename.startswith("salmon_joint"):path=t/f"{filename}.tsv"
    if not path.exists():continue
    df=pd.read_table(path)
    # Stable IDs support comparison despite different symbol releases.
    if "gene_id" in df.columns:
        df_ids=df.copy()
    else:
        df_ids=df.copy()
        df_ids["gene_id"]=crosswalk.vM10_gene_id.reindex(df.gene_symbol).to_numpy()
    df_ids=df_ids.dropna(subset=["gene_id"])
    df_ids=df_ids[~df_ids.gene_id.duplicated(keep=False)].set_index("gene_id")
    id_data[label]=df_ids
    # Exact conventional names are used for the candidate summary.
    df=df.dropna(subset=["gene_symbol"])
    df=df[~df.gene_symbol.duplicated(keep=False)].set_index("gene_symbol")
    all_data[label]=df
    sub=df.reindex(targets).reset_index()
    keep=["gene_symbol","baseMean","log2FoldChange","lfcSE","pvalue","padj",
          "ci95_low_log2","ci95_high_log2"]
    sub=sub[keep]
    sub["source"]=label
    comparison.append(sub)
pd.concat(comparison,ignore_index=True).to_csv(t/"all_candidate_quantifications.tsv",sep="	",index=False)

pairs=[("adult_workbook","adult_te"),("adult_workbook","adult_salmon"),("adult_te","adult_salmon"),
       ("adult_te_adjusted","adult_salmon_adjusted"),("early_workbook","early_salmon"),
       ("early_workbook_adjusted","early_salmon_adjusted"),
       ("early_workbook_adjusted","early_salmon_original_only_adjusted"),("early_alternate","early_salmon"),
       ("early_salmon_original_only_adjusted","early_salmon_adjusted")]
rows=[]
for xname,yname in pairs:
    if xname not in id_data or yname not in id_data:continue
    x=id_data[xname];y=id_data[yname]
    common=x.index.intersection(y.index)
    a=x.loc[common];b=y.loc[common]
    for threshold in (0,10,50,100):
        valid=(a.baseMean>=threshold)&(b.baseMean>=threshold)&a.log2FoldChange.notna()&b.log2FoldChange.notna()
        l=a.log2FoldChange[valid].to_numpy();r=b.log2FoldChange[valid].to_numpy()
        comparable=np.isfinite(l)&np.isfinite(r);l=l[comparable];r=r[comparable]
        common_large=(np.abs(l)>=.25)&(np.abs(r)>=.25)
        source_large=np.abs(l)>=.5
        rows.append(dict(source1=xname,source2=yname,min_baseMean_each=threshold,n_common=len(l),
                         pearson=np.corrcoef(l,r)[0,1],spearman=spearmanr(l,r).statistic,
                         median_abs_effect_diff=np.median(np.abs(l-r)),
                         both_abs_lfc_gt_025_n=common_large.sum(),
                         both_abs_lfc_gt_025_same_sign_n=np.sum(np.sign(l[common_large])==np.sign(r[common_large])),
                         source1_abs_lfc_gt_05_n=source_large.sum(),
                         source1_abs_lfc_gt_05_same_sign_n=np.sum(np.sign(l[source_large])==np.sign(r[source_large]))))
pd.DataFrame(rows).to_csv(t/"gene_quantification_agreement.tsv",sep="	",index=False)
