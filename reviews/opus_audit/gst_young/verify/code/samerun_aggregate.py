# research/reviews/opus_audit/gst_young/verify/code/samerun_aggregate.py
"""GY2 confound check at the aggregate level: same-run (260404) adult 1 v 1 vs P12 2 v 2 genotype effects at the
6,418 lab adult-up sites (independent featureCounts), on the lib scale (share of autosomal fragments) and the
rel scale (relative to the 17,640 unchanged adult peaks, lab FDR > 0.5). A 1 v 1 has no replicate variance, so
uncertainty is borrowed: (a) pooled within-genotype library SD over the two 5 v 5 runs (P13, adult 250917);
(b) adult-250917 SD for the adult side and P13 SD for the P12 side. Approximate intervals (t, df of the donor runs)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify"); RES = Path(__file__).resolve().parents[1] / "results"
M = pd.read_csv(SCR / "fc_adult_autosomal.tsv.gz", sep="\t"); L = pd.read_csv(RES / "fc_libraries.tsv", sep="\t", dtype={"run": str})
up = ((M.FDR < 0.05) & (M.Fold > 0)).values; ns = (M.FDR > 0.5).values
cu = M.loc[up, L.lib].sum(axis=0).values; cn = M.loc[ns, L.lib].sum(axis=0).values
rows = []
for scale, v in (("lib", np.log2(cu / L.tot_aut.values)), ("rel", np.log2(cu / cn))):
    L["v"] = v
    def eff(g):
        return L[(L.grp == g) & (L.genotype == "mut")].v.mean() - L[(L.grp == g) & (L.genotype == "ctrl")].v.mean()
    def sd_of(groups):
        ss, df = 0.0, 0
        for g in groups:
            for gt in ("ctrl", "mut"):
                x = L[(L.grp == g) & (L.genotype == gt)].v.values; ss += ((x - x.mean()) ** 2).sum(); df += len(x) - 1
        return np.sqrt(ss / df), df
    d = eff("a260404") - eff("P12")
    sp, dfp = sd_of(["P13", "a250917"]); sa, dfa = sd_of(["a250917"]); sy, dfy = sd_of(["P13"])
    se_a = sp * np.sqrt(1 + 1 + 0.5 + 0.5)
    se_b = np.sqrt(sa ** 2 * 2 + sy ** 2 * 1)
    df_b = se_b ** 4 / ((sa ** 2 * 2) ** 2 / dfa + (sy ** 2) ** 2 / dfy)
    for lab, se, df in (("pooled SD (P13 + a250917)", se_a, dfp), ("adult SD for 260404 side, P13 SD for P12 side", se_b, df_b)):
        t = stats.t.ppf(0.975, df)
        rows.append(dict(scale=scale, a260404=eff("a260404"), P12=eff("P12"), difference=d,
                         unchanged_peaks_a260404=None, sd_model=lab, se=se, df=df, lo=d - t * se, hi=d + t * se,
                         sd_pooled=sp, sd_adult250917=sa, sd_P13=sy))
# library-wide offset at unchanged adult peaks (lib scale) for context
L["ns"] = np.log2(cn / L.tot_aut.values)
for g in ("a260404", "P12", "a250917", "P13"):
    print(g, "unchanged-peak lib-scale genotype effect",
          L[(L.grp == g) & (L.genotype == "mut")].ns.mean() - L[(L.grp == g) & (L.genotype == "ctrl")].ns.mean())
out = pd.DataFrame(rows).drop(columns=["unchanged_peaks_a260404"])
pd.set_option("display.width", 250); print(out.to_string()); out.to_csv(RES / "samerun_aggregate.tsv", sep="\t", index=False)
