#!/usr/bin/env python
# research/investigations/perturbation_rna/gradient_expression_link.py
"""Does Bap1 relative RNA follow the independent Top1/2b intronic-gradient response?"""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr,spearmanr
from normal_links import input_effects,FEATURES,category_design

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def main():
    coverage=pd.read_table(OUT/"coverage_common_fans_effects.tsv.gz")
    ext=["etv1_intronic_gradient_pc0","top1_2b_intronic_gradient_pc0",
         "etv1_lfc_full_body_pc1_median_centered","top1_2b_lfc_full_body_pc1_median_centered"]
    starts=["etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic",
            "top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic"]
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal=[f"{name}_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    effects,_=input_effects()
    estimates=[]
    for stage,b in effects.groupby("stage"):
        frame=coverage.merge(b[["gid","bap1","baseline"]],on="gid",validate="one_to_one")
        frame=frame.merge(ref[["gid",*normal,*specificity]],on="gid",validate="one_to_one")
        eligible=(frame.length>=100000)&frame.biotype.eq("protein_coding")&frame.baseline.ge(10)&frame.bap1.notna()
        for min_signal in (1,5):
            for clean in (False,True):
                data=frame.loc[eligible&(frame[starts]>=min_signal).all(axis=1)&
                   (~frame.overlap_other_gene if clean else True)].dropna(subset=ext+normal+specificity).reset_index(drop=True)
                base=category_design(data)
                for column in starts:
                    base[column]=np.log2(data[column]+1)
                base=sm.add_constant(base)
                adjusted=pd.concat([base,data[normal+specificity]],axis=1)
                models=[("raw_single",sm.add_constant(data[ext])),
                        ("baseline_length",pd.concat([base,data[ext]],axis=1)),
                        ("plus_normal_specificity",pd.concat([adjusted,data[ext]],axis=1))]
                for label,X in models:
                    fit=sm.OLS(data.bap1,X).fit(cov_type="cluster",cov_kwds={"groups":data.block})
                    for term in ext:
                        low,high=fit.conf_int().loc[term]
                        estimates.append(dict(stage=stage,min_signal=min_signal,exclude_overlaps=clean,n=len(data),
                            model=label,term=term,beta=fit.params[term],ci_low=low,ci_high=high,
                            pairwise_pearson=pearsonr(data.bap1,data[term]).statistic,
                            pairwise_spearman=spearmanr(data.bap1,data[term]).statistic,r2=fit.rsquared))
    pd.DataFrame(estimates).to_csv(OUT/"coverage_gradient_bap1_expression_models.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
