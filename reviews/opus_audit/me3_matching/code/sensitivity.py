# research/reviews/opus_audit/me3_matching/code/sensitivity.py
"""Sensitivity of the adjusted excess to how covariates are measured.

(1) covariates from ALL adult libraries (not held out by collection date): more precise, but same-date
    preparations may share technical covariance with the H3K27me3 outcome;
(2) held-out covariates plus the evaluated pair's own control H3K27me3 density (regression-to-the-mean
    risk; shown only as a bound).
Reported for the overlay GLM (model a) and entropy balancing with squares, vs none and vs invariant.
"""
import numpy as np
import pandas as pd

import analysis as A
import decompose as Dm
import models as Mo

S = A.S
RES = A.RES


def main():
    rows = []
    for p in A.PAIRS:
        for variant in ["heldout", "all_libraries", "heldout_plus_own_me3"]:
            X = A.covariates(p, heldout=(variant != "all_libraries"))
            cols = list(A.BAL)
            sq = list(A.SQ)
            if variant == "heldout_plus_own_me3":
                cols = cols + ["me3_ctrl_own_diag"]
                sq = sq + ["me3_ctrl_own_diag"]
            for cg, cc in [("none", 0), ("invariant", 3)]:
                r = Dm.run(p, X, A.group_idx(4, 1), A.group_idx(4, cc), cols, sq)
                rows.append(dict(pair=p, variant=variant, method="ebal_squares", comparator=cg, excess=r["excess"],
                                 ess_comp=r["ess_comp"], ub_change_comp=r["ub_change_comp"]))
            ovl = S.ovl.to_numpy()
            X["ov_up"] = (ovl == 1).astype(float)
            X["ov_down"] = (ovl == 2).astype(float)
            X["ov_inv"] = (ovl == 3).astype(float)
            g = Mo.glm_pair(p, X, ["ov_up", "ov_down", "ov_inv"] + cols, S.lab.to_numpy() == 4)
            for t in g:
                if t["term"] in ("ov_up", "ov_inv"):
                    rows.append(dict(pair=p, variant=variant, method="glm_overlay+cov", comparator="none(baseline)",
                                     term=t["term"], excess=t["coef_log2_per_unit"]))
            print(p, variant, "done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(RES / "sensitivity_covariate_sources.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    R["term"] = R.get("term", pd.Series(index=R.index)).fillna("")
    print(R.pivot_table(index=["method", "comparator", "term", "variant"], columns="pair", values="excess").round(3)
          .assign(mean=lambda d: d.mean(axis=1).round(3)).to_string())


if __name__ == "__main__":
    main()
