#!/usr/bin/env python
# research/investigations/perturbation_rna/nominal_block_agreement.py
"""Compare nominal replicate-block and primary edgeR models on the same tested genes."""
from pathlib import Path
import argparse
import pandas as pd
from scipy.stats import pearsonr

OUT=Path(__file__).resolve().parent/"results"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel",choices=["etv1_provisional","etv1","top1_2b"],required=True)
    args=parser.parse_args()
    rows=[]
    for measure in ("exon","body","introns"):
        name="public_de" if measure=="exon" else "public_de_"+measure
        a=pd.read_table(OUT/name/f"{args.panel}_effects.tsv.gz")
        b=pd.read_table(OUT/(name+"_nominal_block")/f"{args.panel}_effects.tsv.gz")
        common=a.merge(b,on="gene_id",suffixes=("_unblocked","_blocked"),validate="one_to_one")
        for model,field in (("LRT","FDR"),("QL","QL_FDR")):
            primary=common[field+"_unblocked"].lt(.01)
            blocked=common[field+"_blocked"].lt(.01)
            rows.append(dict(measure=measure,model=model,n_primary=len(a),n_blocked=len(b),n_common=len(common),
                effect_r=pearsonr(common.logFC_unblocked,common.logFC_blocked).statistic,
                median_abs_effect_diff=(common.logFC_unblocked-common.logFC_blocked).abs().median(),
                n_primary_q01=int(primary.sum()),n_blocked_q01=int(blocked.sum()),n_both=int((primary&blocked).sum()),
                n_primary_only=int((primary&~blocked).sum()),n_blocked_only=int((~primary&blocked).sum())))
    label="provisional" if args.panel=="etv1_provisional" else args.panel
    pd.DataFrame(rows).to_csv(OUT/f"{label}_nominal_block_agreement.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
