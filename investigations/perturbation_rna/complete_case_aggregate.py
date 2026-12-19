#!/usr/bin/env python
# research/investigations/perturbation_rna/complete_case_aggregate.py
"""Unadjusted correlation on the exact normal-reference complete-case population."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
from normal_links import input_effects,FEATURES
from aggregate_summary import block_resample,rdiff

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"

def main():
    common=pd.read_table(OUT/"coverage_cross_assay_common.tsv.gz")
    effects,_=input_effects()
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal=[name+"_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    starts=["etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","brd4_baseline","normalTRAP_baseline"]
    panels=["etv1_exon","top1_2b_exon","brd4_exon","normalTRAP_exon"]
    rows=[]
    for stage,b in effects.groupby("stage"):
        frame=common.merge(b[["gid","bap1","baseline"]],on="gid",validate="one_to_one")
        frame=frame.merge(ref[["gid",*normal,*specificity]],on="gid",validate="one_to_one")
        eligible=frame.biotype.eq("protein_coding")&frame.bap1.notna()&frame.baseline.ge(10)
        data=frame.loc[eligible&(frame[starts]>=1).all(axis=1)].dropna(subset=normal+specificity+panels)
        for key in panels:
            rows.append(dict(stage=stage,panel=key,n=len(data),pearson=pearsonr(data.bap1,data[key]).statistic,
                             spearman=spearmanr(data.bap1,data[key]).statistic))
        for a,b in [("brd4_exon","etv1_exon"),("etv1_exon","top1_2b_exon")]:
            lo,hi=block_resample(data,["bap1",a,b],rdiff)
            rows.append(dict(stage=stage,panel=a+"_minus_"+b,n=len(data),
                             pearson=pearsonr(data.bap1,data[a]).statistic-pearsonr(data.bap1,data[b]).statistic,
                             ci_low=lo,ci_high=hi))
    pd.DataFrame(rows).to_csv(OUT/"coverage_cross_assay_complete_case_unadjusted.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
