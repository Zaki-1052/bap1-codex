# research/reviews/opus_audit/me3_matching/code/decompose.py
"""Which covariate removes how much of the H3K27me3 excess at active ub-up bins?

For each pair and comparator (none, invariant), entropy-balance the comparator territory on
(i) one covariate group at a time, (ii) all groups but one, (iii) all groups with first moments
only, and report the excess, the comparator ESS and the territory-weighted held-out ub change of
the re-weighted comparator (to show whether balancing pulls in comparators that also gain ub).
"""
from pathlib import Path

import numpy as np
import pandas as pd

import analysis as A

S = A.S
RES = A.RES
GROUPS = {
    "acetylation": (["ac_ctrl", "ac_change"], ["ac_ctrl", "ac_change"]),
    "ac_level_only": (["ac_ctrl"], ["ac_ctrl"]),
    "ac_change_only": (["ac_change"], ["ac_change"]),
    "ub_level": (["ub_ctrl"], ["ub_ctrl"]),
    "me3_baseline": (["me3_ctrl_adult_other", "me3_ctrl_p12"], ["me3_ctrl_adult_other", "me3_ctrl_p12"]),
    "size": (["log2_width"], ["log2_width"]),
    "composition": (["frac_k4", "frac_atac", "frac_ac", "k4_ctrl"], []),
}
MAIN = ["acetylation", "ub_level", "me3_baseline", "size", "composition"]


def run(p, X, t_idx, c_idx, cols, sq):
    cl, ml, d = A.pair_info(p)
    Mv, Cv, NM, NC = A.CNT[ml], A.CNT[cl], A.TOT[ml], A.TOT[cl]
    q = S.n_bins.to_numpy().astype(float)
    qt, qc = q[t_idx], q[c_idx]
    e_t = A.share_ratio(Mv[t_idx], Cv[t_idx], np.ones(t_idx.size), NM, NC)
    if cols:
        D = A.design(X, cols, sq)
        target = [A.wmean(D[c].to_numpy()[t_idx], qt) for c in D.columns]
        w, info = A.entropy_balance(D.iloc[c_idx], qc, target)
    else:
        w, info = qc / qc.sum(), dict(max_std_gap=0.0)
    e_c = A.share_ratio(Mv[c_idx], Cv[c_idx], w / qc, NM, NC)
    ub = X.ub_change.to_numpy()
    return dict(excess=e_t - e_c, E_comp=e_c, ess_comp=A.ess(w), max_std_gap=info["max_std_gap"],
                ub_change_treated=A.wmean(ub[t_idx], qt), ub_change_comp=float(np.sum(w * ub[c_idx])),
                ac_change_treated=A.wmean(X.ac_change.to_numpy()[t_idx], qt),
                ac_change_comp=float(np.sum(w * X.ac_change.to_numpy()[c_idx])))


def main():
    rows = []
    for p in A.PAIRS:
        X = A.covariates(p, heldout=True)
        for cg, cc in [("none", 0), ("invariant", 3)]:
            t_idx = A.group_idx(4, 1)
            c_idx = A.group_idx(4, cc)
            specs = [("unadjusted", [], [])]
            for g in GROUPS:
                specs.append((f"only:{g}", GROUPS[g][0], GROUPS[g][1]))
            for g in MAIN:
                cols = sum([GROUPS[h][0] for h in MAIN if h != g], [])
                sq = sum([GROUPS[h][1] for h in MAIN if h != g], [])
                specs.append((f"all_but:{g}", cols, sq))
            allc = sum([GROUPS[h][0] for h in MAIN], [])
            alls = sum([GROUPS[h][1] for h in MAIN], [])
            specs.append(("all_first_moments", allc, []))
            specs.append(("all_with_squares", allc, alls))
            for name, cols, sq in specs:
                r = run(p, X, t_idx, c_idx, cols, sq)
                r.update(pair=p, comparator=cg, spec=name)
                rows.append(r)
                print(p, cg, name, round(r["excess"], 3), round(r["ess_comp"], 1), round(r["ub_change_comp"], 3), flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(RES / "decomposition.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(R.pivot_table(index=["comparator", "spec"], columns="pair", values="excess").round(3).assign(
        mean=lambda d: d.mean(axis=1).round(3)).to_string())


if __name__ == "__main__":
    main()
