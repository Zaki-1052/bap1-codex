# research/reviews/opus_audit/code_delegates_2/code/library_level_all.py
"""Library-level OLS (log2 share ~ date + genotype) for the other_assays headline quantities.

Uses every library once and estimates scatter from same-date replicates, instead of averaging numbered pairs
(whose within-date assignment is arbitrary). Quantities per library:
  share_c        = log2 share of class/cell c (genotype coefficient = mean log2 mut/ctrl share ratio, date-adjusted)
  c_minus_quiet  = log2(s_c / s_quiet)
  activeup_minus_activenone = log2(s_active__up / s_active__none) (the H3K27me3 +1.14 vs +0.48 contrast)
Reports the genotype coefficient, its SE, residual df and a t 95% interval. Input: results/recount_cells.tsv.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]


def fit(d, y):
    X = pd.get_dummies(d[["date"]], drop_first=True).astype(float)
    X.insert(0, "icpt", 1.0)
    X["mut"] = (d.genotype == "mut").astype(float).values
    A, yy = X.values, d[y].values
    beta, *_ = np.linalg.lstsq(A, yy, rcond=None)
    res = yy - A @ beta
    df = len(yy) - np.linalg.matrix_rank(A)
    if df < 1:
        return beta[-1], np.nan, df, np.nan, np.nan
    s2 = (res ** 2).sum() / df
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[-1, -1])
    h = stats.t.ppf(0.975, df) * se
    return beta[-1], se, df, beta[-1] - h, beta[-1] + h


def main():
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"pair": str, "date": str})
    tot = sum(C[f"n_{c}__{o}"] for c in CLS7 for o in OV)
    S = pd.DataFrame({f"{c}__{o}": C[f"n_{c}__{o}"] / tot for c in CLS7 for o in OV})
    for c in CLS7:
        S[c] = sum(S[f"{c}__{o}"] for o in OV)
    S["quiet"] = S.quiet_inter + S.quiet_genic
    for o in OV[1:]:
        S[f"ov_{o}"] = sum(C[f"n_{c}__{o}"] for c in CLS7 + ["unreadable"]) / tot
    S["hox"] = C.n_hox / tot
    S = pd.concat([C[["assay", "sample", "genotype", "date"]], S], axis=1)
    Q = {"share me3_only": lambda s: np.log2(s.me3_only), "share quiet": lambda s: np.log2(s.quiet),
         "share active": lambda s: np.log2(s.active), "share ov_up": lambda s: np.log2(s.ov_up),
         "share ov_down": lambda s: np.log2(s.ov_down), "share hox": lambda s: np.log2(s.hox),
         "me3_only - quiet": lambda s: np.log2(s.me3_only / s.quiet),
         "ov_down - quiet": lambda s: np.log2(s.ov_down / s.quiet),
         "hox - quiet": lambda s: np.log2(s.hox / s.quiet),
         "active__up - active__none": lambda s: np.log2(s.active__up / s.active__none),
         "share active__up": lambda s: np.log2(s.active__up), "share active__none": lambda s: np.log2(s.active__none)}
    rows = []
    for a, g in S.groupby("assay"):
        subsets = [("all", g)]
        if a == "RING1B_adult":
            subsets.append(("deleted mutants only (mut3, mut4)", g[~g["sample"].isin(["Ring1Bmut1", "Ring1Bmut2"])]))
        if a == "H2AK119ub_adult_reference":
            subsets.append(("without Ctrl3", g[g["sample"] != "H2AK119ubLateCtrl3"]))
        for lab, d in subsets:
            d = d.copy()
            for q, f in Q.items():
                d["y"] = f(d)
                b, se, df, lo, hi = fit(d, "y")
                rows.append(dict(assay=a, subset=lab, n_lib=len(d), n_dates=d.date.nunique(), quantity=q,
                                 estimate=b, se=se, df=df, lo=lo, hi=hi))
    D = pd.DataFrame(rows)
    D.to_csv(HERE / "results/library_level_all.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(D.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
