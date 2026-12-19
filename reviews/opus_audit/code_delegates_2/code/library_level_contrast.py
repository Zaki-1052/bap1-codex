# research/reviews/opus_audit/code_delegates_2/code/library_level_contrast.py
"""Library-level OLS for scale-free share contrasts of adult H2AK119ub (12 libraries, 4 dates).

For each library L_c = log2(s_c / s_quiet). The genotype effect on L is exactly the 'c minus quiet' contrast.
Fit L ~ date + genotype by OLS (df = 12 - 5 = 7) and report the genotype coefficient with a t(7) 95% interval.
This uses every library once, weights 2v2 dates more than 1v1 dates, and estimates library-level scatter from
the within-date replicates instead of from four date means. Also reported: the same fit dropping Ctrl3
(Cre-carrying control) and the residual SD.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
CLS = ["me3_only", "active", "flank", "ub_other", "bivalent", "ov_down", "ov_up", "quiet_genic", "quiet_inter"]


def fit(d, y):
    X = pd.get_dummies(d[["date"]], drop_first=True).astype(float)
    X.insert(0, "icpt", 1.0)
    X["mut"] = (d.genotype == "mut").astype(float).values
    A, yy = X.values, d[y].values
    beta, *_ = np.linalg.lstsq(A, yy, rcond=None)
    res = yy - A @ beta
    df = len(yy) - np.linalg.matrix_rank(A)
    s2 = (res ** 2).sum() / df
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[-1, -1])
    h = stats.t.ppf(0.975, df) * se
    return beta[-1], se, df, beta[-1] - h, beta[-1] + h, np.sqrt(s2)


def main():
    ls = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv", sep="\t", dtype={"date": str})
    ls = ls[ls["mark"] == "H2AK119ubLate"].copy()
    rows = []
    for subset, d in [("all 12", ls), ("without H2AK119ubLateCtrl3", ls[ls.public_name != "H2AK119ubLateCtrl3"])]:
        for c in CLS:
            d = d.copy()
            d["L"] = np.log2(d[f"s_{c}"] / d.s_quiet)
            b, se, df, lo, hi, rsd = fit(d, "L")
            rows.append(dict(subset=subset, contrast=f"{c} - quiet", estimate=b, se=se, df=df, lo=lo, hi=hi, resid_sd=rsd))
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "library_level_contrast.tsv", sep="\t", index=False, float_format="%.5g")
    print(D.round(4).to_string(index=False))
    print("ESC one-eighth: -0.0549; one-quarter: -0.1099")


if __name__ == "__main__":
    main()
