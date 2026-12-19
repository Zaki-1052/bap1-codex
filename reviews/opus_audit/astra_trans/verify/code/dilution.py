# research/reviews/opus_audit/astra_trans/verify/code/dilution.py
"""Random-ligation dilution scenario for the developmental contrast (verifier, unit astra_trans).

Scenario (an illustration, not a bound): adult libraries contain no random-ligation trans
contacts; the true trans fraction is the same at both ages (taken as the adult mean of the same
genotype); all extra P13 trans is random ligation with preference 1 under the conditional benchmark.
Then observed preference p_obs ~ (1 - s) p_true + s, with s the random share of P13 trans contacts.
Two ways to get s from trans fractions t (P13) and t0 (adult):
  share: s = 1 - t0 / t          (real trans stays at t0 of the whole library, so the random contacts
                                  displace cis; real-only trans fraction is then t0/(1 - t + t0) > t0)
  odds:  s = (t - t0) / (t (1 - t0))   (random contacts added on top of unchanged real cis and trans;
                                  real-only trans fraction equals t0, i.e. the stated equal-true-fraction assumption)
[Docstring corrected after the 20:17:19 UTC freeze (20:22 UTC); the code is unchanged.]
Usage: python -I dilution.py RESULTS_DIR   (reads library_values.tsv; writes dilution.tsv)
"""
import os
import sys
import numpy as np
import pandas as pd


def main():
    out = sys.argv[1]
    lib = pd.read_csv(os.path.join(out, "library_values.tsv"), sep="\t")
    rows = []
    for tf in ("tf_all_autosomal", "tf_masked", "tf_masked_over_total"):
        for kind in ("share", "odds"):
            for panel in ("bal_enh_pref", "bal_gene_pref"):
                res = dict(tf=tf, s_version=kind, panel=panel)
                for geno in ("ctrl", "mut"):
                    a = lib[(lib.age == "adult") & (lib.genotype == geno)]
                    p = lib[(lib.age == "P13") & (lib.genotype == geno)]
                    t0 = a[tf].mean()
                    t = p[tf].to_numpy()
                    s = 1 - t0 / t if kind == "share" else (t - t0) / (t * (1 - t0))
                    p_true = (p[panel].to_numpy() - s) / (1 - s)
                    gm_adult = np.exp(np.mean(np.log(a[panel])))
                    gm_obs = np.exp(np.mean(np.log(p[panel])))
                    gm_true = np.exp(np.mean(np.log(p_true)))
                    res[f"{geno}_s_mean"] = s.mean()
                    res[f"{geno}_change_observed_pct"] = 100 * (gm_adult / gm_obs - 1)
                    res[f"{geno}_change_scenario_pct"] = 100 * (gm_adult / gm_true - 1)
                rows.append(res)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out, "dilution.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    # Within-P13 handle: does preference fall as trans fraction rises, within genotype?
    p = lib[lib.age == "P13"].copy()
    for tf in ("tf_all_autosomal", "tf_masked"):
        y = np.log2(p["bal_enh_pref"]) - p.groupby("genotype")["bal_enh_pref"].transform(lambda v: np.log2(v).mean())
        x = p[tf] - p.groupby("genotype")[tf].transform("mean")
        slope = np.sum(x * y) / np.sum(x * x)
        r = np.corrcoef(x, y)[0, 1]
        print(f"P13 within-genotype: {tf} slope log2 pref per unit tf {slope:.3f}, r {r:.3f} (n=6, 4 residual df)")
    for tf in ("tf_all_autosomal",):
        print(p[["library", tf, "bal_enh_pref", "bal_gene_pref", "chrY_per_million"]].to_string(index=False))


if __name__ == "__main__":
    main()
