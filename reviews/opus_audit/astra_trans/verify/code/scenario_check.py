# research/reviews/opus_audit/astra_trans/verify/code/scenario_check.py
"""Uncertainty for the trans-fraction scenarios (verifier, unit astra_trans; written after the freeze).

1. Within-age OLS slope of log2 preference on trans fraction with a genotype term (n = 6, 3 residual df):
   coefficient, SE and 95% t interval.
2. Genotype-by-age interaction (Welch, four groups) on scenario-adjusted per-library P13 log2 preferences:
   dilution share form s = 1 - t0/t (random contacts displace cis; real trans stays t0 of the library),
   dilution odds form s = (t - t0)/(t(1 - t0)) (real contacts keep trans fraction t0, the auditor's stated
   assumption), and the within-age-slope calibration. t0 = adult mean of the same genotype.
Usage: python -I scenario_check.py RESULTS_DIR
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats


def welch(groups):
    est = sum(s * np.mean(v) for s, v in groups)
    terms = [np.var(v, ddof=1) / len(v) for _, v in groups]
    se2 = sum(terms)
    df = se2 ** 2 / sum(t ** 2 / (len(v) - 1) for t, (_, v) in zip(terms, groups))
    q = stats.t.ppf(0.975, df)
    return est, est - q * np.sqrt(se2), est + q * np.sqrt(se2), df


def pct(x):
    return 100 * (2.0 ** x - 1)


def main():
    out = sys.argv[1]
    lib = pd.read_csv(os.path.join(out, "library_values.tsv"), sep="\t")
    slopes = []
    for tf in ("tf_masked_over_total", "tf_all_autosomal"):
        for age in ("P13", "adult"):
            g = lib[lib.age == age]
            for panel in ("bal_enh_pref", "bal_gene_pref"):
                y = np.log2(g[panel]).to_numpy()
                X = np.c_[np.ones(len(g)), (g.genotype == "mut").astype(float), g[tf]]
                b, *_ = np.linalg.lstsq(X, y, rcond=None)
                resid = y - X @ b
                dfr = len(y) - X.shape[1]
                cov = np.sum(resid ** 2) / dfr * np.linalg.inv(X.T @ X)
                se = np.sqrt(cov[2, 2])
                q = stats.t.ppf(0.975, dfr)
                slopes.append(dict(tf=tf, age=age, panel=panel, slope=b[2], se=se, lo=b[2] - q * se, hi=b[2] + q * se, df=dfr))
    sdf = pd.DataFrame(slopes)
    sdf.to_csv(os.path.join(out, "tf_slope_intervals.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(sdf.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()

    rows = []
    for tf in ("tf_masked_over_total", "tf_all_autosomal"):
        for panel in ("bal_enh_pref", "bal_gene_pref"):
            for scen in ("observed", "share", "odds", "calib_P13_slope", "calib_adult_slope"):
                y = {}
                for geno in ("ctrl", "mut"):
                    a = lib[(lib.age == "adult") & (lib.genotype == geno)]
                    p = lib[(lib.age == "P13") & (lib.genotype == geno)]
                    t0, t = a[tf].mean(), p[tf].to_numpy()
                    po = p[panel].to_numpy()
                    if scen == "observed":
                        yp = np.log2(po)
                    elif scen in ("share", "odds"):
                        s = 1 - t0 / t if scen == "share" else (t - t0) / (t * (1 - t0))
                        yp = np.log2(1 + (po - 1) / (1 - s))
                    else:
                        age = "P13" if scen == "calib_P13_slope" else "adult"
                        b = float(sdf[(sdf.tf == tf) & (sdf.age == age) & (sdf.panel == panel)].slope.iloc[0])
                        yp = np.log2(po) + b * (t0 - t)
                    y[("P13", geno)] = yp
                    y[("adult", geno)] = np.log2(a[panel].to_numpy())
                dev_c = welch([(1, y[("adult", "ctrl")]), (-1, y[("P13", "ctrl")])])
                dev_m = welch([(1, y[("adult", "mut")]), (-1, y[("P13", "mut")])])
                inter = welch([(1, y[("adult", "mut")]), (-1, y[("P13", "mut")]), (-1, y[("adult", "ctrl")]), (1, y[("P13", "ctrl")])])
                p13g = welch([(1, y[("P13", "mut")]), (-1, y[("P13", "ctrl")])])
                rows.append(dict(tf=tf, panel=panel, scenario=scen,
                                 ctrl_dev_pct=pct(dev_c[0]), ctrl_lo=pct(dev_c[1]), ctrl_hi=pct(dev_c[2]),
                                 mut_dev_pct=pct(dev_m[0]), mut_lo=pct(dev_m[1]), mut_hi=pct(dev_m[2]),
                                 interaction_pct=pct(inter[0]), int_lo=pct(inter[1]), int_hi=pct(inter[2]), int_df=inter[3],
                                 P13_geno_pct=pct(p13g[0]), P13_geno_lo=pct(p13g[1]), P13_geno_hi=pct(p13g[2])))
    idf = pd.DataFrame(rows)
    idf.to_csv(os.path.join(out, "scenario_interactions.tsv"), sep="\t", index=False, float_format="%.5g")
    print(idf.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main()
