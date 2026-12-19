# research/reviews/opus_audit/me3_matching/code/converse_balance.py
"""Symmetric converse test: at matched H2AK119ub change, does H3K27ac loss go with H3K27me3 gain?

Treated = active segments whose held-out H3K27ac change is <= -0.5 log2; comparator = active
segments with |held-out H3K27ac change| <= 0.2. Comparator territory is entropy-balanced (ATT) on
held-out ub change (+ square), control ub, control ac (+ square), width (+ square), held-out adult
and P12 control H3K27me3 (+ squares) and composition, i.e. everything except ac change. Run over
all active segments and within each DiffBind overlay group (up, invariant, none).
"""
import numpy as np
import pandas as pd

import analysis as A

S = A.S
RES = A.RES
COLS = ["ub_change", "ub_ctrl", "ac_ctrl", "log2_width", "me3_ctrl_adult_other", "me3_ctrl_p12", "k4_ctrl",
        "frac_k4", "frac_atac", "frac_ac"]
SQ = ["ub_change", "ub_ctrl", "ac_ctrl", "log2_width", "me3_ctrl_adult_other", "me3_ctrl_p12"]


def main():
    rows = []
    lab, ovl = S.lab.to_numpy(), S.ovl.to_numpy()
    q = S.n_bins.to_numpy().astype(float)
    for p in A.PAIRS:
        cl, ml, d = A.pair_info(p)
        Mv, Cv, NM, NC = A.CNT[ml], A.CNT[cl], A.TOT[ml], A.TOT[cl]
        X = A.covariates(p, heldout=True)
        ac = X.ac_change.to_numpy()
        ub = X.ub_change.to_numpy()
        for gname, gsel in [("all_active", lab == 4), ("up", (lab == 4) & (ovl == 1)),
                            ("invariant", (lab == 4) & (ovl == 3)), ("none", (lab == 4) & (ovl == 0))]:
            t_idx = np.flatnonzero(gsel & (ac <= -0.5))
            c_idx = np.flatnonzero(gsel & (np.abs(ac) <= 0.2))
            qt, qc = q[t_idx], q[c_idx]
            e_t = A.share_ratio(Mv[t_idx], Cv[t_idx], np.ones(t_idx.size), NM, NC)
            e_c_raw = A.share_ratio(Mv[c_idx], Cv[c_idx], np.ones(c_idx.size), NM, NC)
            D = A.design(X, COLS, SQ)
            target = [A.wmean(D[c].to_numpy()[t_idx], qt) for c in D.columns]
            w, info = A.entropy_balance(D.iloc[c_idx], qc, target)
            e_c = A.share_ratio(Mv[c_idx], Cv[c_idx], w / qc, NM, NC)
            rec = dict(pair=p, group=gname, n_treated=int(t_idx.size), bp_treated=int(qt.sum() * 50), n_comp=int(c_idx.size),
                       excess_raw=e_t - e_c_raw, excess_adj=e_t - e_c, ess_comp=A.ess(w), max_std_gap=info["max_std_gap"],
                       ub_change_treated=A.wmean(ub[t_idx], qt), ub_change_comp_raw=A.wmean(ub[c_idx], qc),
                       ub_change_comp_adj=float(np.sum(w * ub[c_idx])), ac_change_treated=A.wmean(ac[t_idx], qt),
                       ac_change_comp_adj=float(np.sum(w * ac[c_idx])))

            def fn(mask):
                ti, ci = t_idx[mask[t_idx]], c_idx[mask[c_idx]]
                Dm = A.design(X, COLS, SQ)
                tg = [A.wmean(Dm[c].to_numpy()[ti], q[ti]) for c in Dm.columns]
                ww, _ = A.entropy_balance(Dm.iloc[ci], q[ci], tg)
                return [A.share_ratio(Mv[ti], Cv[ti], np.ones(ti.size), NM, NC) - A.share_ratio(Mv[ci], Cv[ci], ww / q[ci], NM, NC)]
            rec["se_adj_jk"] = float(A.jackknife(fn)[0])
            rows.append(rec)
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(RES / "converse_balance.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(R.pivot_table(index="group", columns="pair", values=["excess_raw", "excess_adj"]).round(3).to_string())
    print(R.groupby("group")[["excess_raw", "excess_adj", "ess_comp", "ub_change_treated", "ub_change_comp_adj"]].mean().round(3))


if __name__ == "__main__":
    main()
