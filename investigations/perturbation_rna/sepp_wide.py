#!/usr/bin/env python
# research/investigations/perturbation_rna/sepp_wide.py
"""Combine stable-ID normal developmental effects and independent expression covariates."""
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def main():
    meta=pd.read_table(OUT/"sepp_gene_annotation.tsv.gz")
    normal=pd.read_table(OUT/"sepp_normal_development.tsv.gz")
    spec=pd.read_table(OUT/"sepp_specificity.tsv.gz")
    wide=meta.copy()
    for contrast,group in normal.groupby("contrast"):
        cols=["gid","logFC","low_cpm","high_cpm","mean_log_difference","FDR"]
        if contrast=="adult_vs_P14_defined":
            cols+=["v2_only_mean_log_difference","v3_only_mean_log_difference"]
        values=group[cols].rename(columns={name:f"{contrast}_{name}" for name in cols if name!="gid"})
        wide=wide.merge(values,on="gid",how="left",validate="one_to_one")
    for (stage,state),group in spec.groupby(["stage","state"]):
        if state not in ("GC_defined","all_GC") or stage not in ("P7","P14","adult (9 weeks)"):
            continue
        stage_name="adult" if stage.startswith("adult") else stage
        cols=["gid","mean_gc_cpm","mean_other_cpm","specificity","min_specificity","max_specificity","n_donors"]
        values=group[cols].rename(columns={name:f"{stage_name}_{state}_{name}" for name in cols if name!="gid"})
        wide=wide.merge(values,on="gid",how="left",validate="one_to_one")
    wide.to_csv(OUT/"sepp_gene_reference.tsv.gz",sep="\t",index=False)


if __name__=="__main__":
    main()
