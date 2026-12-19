# research/reviews/opus_audit/astra_trans/verify/code/calibrate.py
"""Empirical trans-fraction calibration of the developmental contrast (verifier, unit astra_trans).

Scenario: the between-age difference in library trans fraction is entirely technical and acts on
log2 preference with the same per-unit slope as within an age (genotype fixed effect, 3 residual df).
Shift each P13 library to its genotype's adult mean trans fraction and recompute the adult-vs-P13
change. Exploratory extrapolation with n = 6 per age; not an estimate of biology.
Usage: python -I calibrate.py RESULTS_DIR
"""
import os
import sys
import numpy as np
import pandas as pd


def main():
    lib = pd.read_csv(os.path.join(sys.argv[1], "library_values.tsv"), sep="\t")
    sl = pd.read_csv(os.path.join(sys.argv[1], "tf_slopes.tsv"), sep="\t")
    rows = []
    for tf in ("tf_masked_over_total", "tf_all_autosomal"):
        for panel in ("bal_enh_pref", "bal_gene_pref"):
            for slope_age in ("P13", "adult"):
                b = float(sl[(sl.tf == tf) & (sl.age == slope_age) & (sl.panel == panel)].slope_observed.iloc[0])
                res = dict(tf=tf, panel=panel, slope_from=slope_age, slope=b)
                for geno in ("ctrl", "mut"):
                    a = lib[(lib.age == "adult") & (lib.genotype == geno)]
                    p = lib[(lib.age == "P13") & (lib.genotype == geno)]
                    y_adj = np.log2(p[panel]) + b * (a[tf].mean() - p[tf])
                    res[f"{geno}_change_pct"] = 100 * (2 ** (np.log2(a[panel]).mean() - y_adj.mean()) - 1)
                rows.append(res)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(sys.argv[1], "calibrated_development.tsv"), sep="\t", index=False, float_format="%.5g")
    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
