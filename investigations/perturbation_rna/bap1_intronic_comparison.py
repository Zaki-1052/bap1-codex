#!/usr/bin/env python
# research/investigations/perturbation_rna/bap1_intronic_comparison.py
"""Compare existing Bap1 intronic effects with external nuclear RNA, without reprocessing Bap1."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from aggregate_summary import block_resample,rdiff
from normal_links import FEATURES

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
LAB=HERE.parent/"long_genes/results"


def read_inputs():
    lab=pd.read_table(LAB/"gradient_genes.tsv.gz")
    assert lab.gid.is_unique
    lab=lab.rename(columns={"log2FoldChange":"bap1_exon"})
    lab["block"]=lab.chrom+":"+((lab.start+lab.end)//2//5000000).astype(str)
    coverage=pd.read_table(OUT/"coverage_common_fans_effects.tsv.gz")
    fields=["gid","etv1_ctrl_exon_union","top1_2b_ctrl_exon_union",
        "etv1_lfc_intron_only_pc1_median_centered","top1_2b_lfc_intron_only_pc1_median_centered",
        "etv1_lfc_full_body_pc1_median_centered","top1_2b_lfc_full_body_pc1_median_centered",
        "etv1_lfc_exon_union_pc1_median_centered","top1_2b_lfc_exon_union_pc1_median_centered",
        "etv1_intronic_gradient_pc0","top1_2b_intronic_gradient_pc0"]
    merged=lab.merge(coverage[fields],on="gid",validate="one_to_one")
    normal=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    features=[name+"_logFC" for name in FEATURES]+["adult_GC_defined_specificity"]
    merged=merged.merge(normal[["gid",*features]],on="gid",how="left",validate="one_to_one")
    return merged,fields,features


def main():
    frame,fields,features=read_inputs()
    comparisons=[]
    differences=[]
    bvars=["bap1_exon","intronic_total","intronic_ratio"]
    external=fields[3:]
    groups={
        "parent_main":frame.main.eq(True),
        "parent_secondary":frame.main.eq(True)&frame.panel.eq("other"),
        "all_long":frame.long.eq(True)&frame.bap1_exon.notna(),
        "moderate_length":frame.middle.eq(True)
    }
    for label,mask in groups.items():
        for threshold in (1,5):
            select=mask&frame.measured.eq(True)&frame.etv1_ctrl_exon_union.ge(threshold)&frame.top1_2b_ctrl_exon_union.ge(threshold)
            data=frame.loc[select].dropna(subset=external+bvars+features).reset_index(drop=True)
            if len(data)<10:
                continue
            cov=pd.DataFrame({
                "length":np.log2(data.length),
                "bap1_baseline":np.log2(data.baseMean+1),
                "etv1_baseline":np.log2(data.etv1_ctrl_exon_union+1),
                "top_baseline":np.log2(data.top1_2b_ctrl_exon_union+1),
                **{name:data[name] for name in features}})
            design=sm.add_constant(cov)
            for method in ("unadjusted","partial_normal_specificity"):
                values=data[bvars+external+["block"]].copy()
                if method!="unadjusted":
                    terms=bvars+external
                    values[terms]=data[terms]-design.to_numpy()@np.linalg.lstsq(design,data[terms],rcond=None)[0]
                for b in bvars:
                    for ext in external:
                        r=pearsonr(values[b],values[ext]).statistic
                        comparisons.append(dict(group=label,threshold=threshold,model=method,n=len(values),
                            Bap1_measure=b,external_measure=ext,pearson=r,
                            spearman=spearmanr(values[b],values[ext]).statistic))
                for panel in ("etv1","top1_2b"):
                    ext=panel+"_lfc_intron_only_pc1_median_centered"
                    difference=pearsonr(values[ext],values.intronic_total).statistic-pearsonr(values[ext],values.bap1_exon).statistic
                    low,high=block_resample(values,[ext,"intronic_total","bap1_exon"],rdiff)
                    differences.append(dict(group=label,threshold=threshold,model=method,n=len(values),panel=panel,
                        comparison="bap1_intronic_minus_exon_correlation",difference=difference,ci_low=low,ci_high=high))
    pd.DataFrame(comparisons).to_csv(OUT/"coverage_bap1_intronic_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(differences).to_csv(OUT/"coverage_bap1_intronic_exon_difference.tsv",sep="\t",index=False)
    frame.to_csv(OUT/"coverage_bap1_intronic_joined.tsv.gz",sep="\t",index=False)


if __name__=="__main__":
    main()
