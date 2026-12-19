# research/reviews/opus_audit/astra_trans/verify/code/tf_slopes.py
"""Within-age handle on the random-ligation dilution scenario (verifier, unit astra_trans).

Within each age, fit log2 preference ~ genotype + trans fraction (genotype fixed effect; 3 residual df)
for the enhancer and gene panels, and compare with the slope that pure random-ligation dilution would
predict at the group means: d log2 p / d t = -(p - 1) / (t p ln 2) (share version, p_obs = 1 + (p_true - 1) t0 / t).
Exploratory, n = 6 per age. Also prints the raw and balanced per-library P13 values (rank separation).
Usage: python -I tf_slopes.py RESULTS_DIR
"""
import os
import sys
import numpy as np
import pandas as pd


def main():
    lib = pd.read_csv(os.path.join(sys.argv[1], "library_values.tsv"), sep="\t")
    rows = []
    for tf in ("tf_masked_over_total", "tf_all_autosomal"):
        for age in ("P13", "adult"):
            g = lib[lib.age == age]
            for panel in ("bal_enh_pref", "bal_gene_pref"):
                y = np.log2(g[panel]).to_numpy()
                X = np.c_[np.ones(len(g)), (g.genotype == "mut").astype(float), g[tf]]
                b, *_ = np.linalg.lstsq(X, y, rcond=None)
                p = 2 ** y.mean()
                t = g[tf].mean()
                pred = -(p - 1) / (t * p * np.log(2))
                rows.append(dict(tf=tf, age=age, panel=panel, slope_observed=b[2], slope_full_dilution=pred,
                                 ratio=b[2] / pred, geno_coef_pct=100 * (2 ** b[1] - 1)))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(sys.argv[1], "tf_slopes.tsv"), sep="\t", index=False, float_format="%.5g")
    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    p13 = lib[lib.age == "P13"][["library", "raw_enh_pref", "bal_enh_pref"]]
    print(p13.to_string(index=False))


if __name__ == "__main__":
    main()
