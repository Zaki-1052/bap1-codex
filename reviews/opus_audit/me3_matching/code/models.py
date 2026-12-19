# research/reviews/opus_audit/me3_matching/code/models.py
"""me3_matching audit, part 2 (continuous models, converse test, discriminating checks).

1. Per-pair binomial GLM over active segments: mutant count out of mutant+control count with offset
   log(N_M/N_C); the logit coefficient is a change in log(mutant/control share ratio), reported in
   log2 units. Models: (a) DiffBind overlay indicators + covariates; (b) continuous held-out ub change
   + covariates; (c) (b) + held-out ac change. Chromosome-clustered SEs. Replication unit = pair.
2. Converse: 2-D grid of held-out ub change x held-out ac change (quintiles of active territory),
   per-pair share-ratio effect in every cell; and the ac-change slope within ub-change strata.
3. Discriminating check: ub-up bins outside the active class (quiet, flank, ub_other) gain about as
   much H3K27me3 share; report their held-out ac level/change and ub level/change.
4. Mirror: active bins with no DiffBind ub call, split by held-out ac change.
5. Reliability of ub and ac change: correlation between estimates from disjoint collection dates.
6. Element-level sensitivity (whole active elements: any ub-up bin vs no DiffBind ub bin).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

import analysis as A

S, M, CNT, TOT = A.S, A.M, A.CNT, A.TOT
RES = A.RES
LN2 = np.log(2)


def glm_pair(p, X, formula_cols, mask):
    cl, ml, d = A.pair_info(p)
    y1, y0 = CNT[ml][mask], CNT[cl][mask]
    keep = (y1 + y0) > 0
    Xm = X.loc[mask].loc[keep, formula_cols].copy()
    Z = (Xm - Xm.mean()) / Xm.std()
    Z = sm.add_constant(Z)
    off = np.full(keep.sum(), np.log(TOT[ml] / TOT[cl]))
    endog = np.column_stack([y1[keep], y0[keep]])
    mod = sm.GLM(endog, Z, family=sm.families.Binomial(), offset=off)
    fit = mod.fit(cov_type="cluster", cov_kwds={"groups": A.CHROM[mask][keep]})
    sds = Xm.std()
    out = []
    for c in formula_cols:
        out.append(dict(pair=p, term=c, coef_log2_per_sd=fit.params[c] / LN2, se_log2_per_sd=fit.bse[c] / LN2,
                        sd=float(sds[c]), coef_log2_per_unit=fit.params[c] / LN2 / sds[c], n_seg=int(keep.sum())))
    return out


def share_effect(p, idx):
    cl, ml, d = A.pair_info(p)
    return A.share_ratio(CNT[ml][idx], CNT[cl][idx], np.ones(idx.size), TOT[ml], TOT[cl])


def tw_quantile_cuts(x, q, k):
    o = np.argsort(x)
    cw = np.cumsum(q[o]) / q.sum()
    return [x[o][np.searchsorted(cw, j / k)] for j in range(1, k)]


def main():
    lab, ovl = S.lab.to_numpy(), S.ovl.to_numpy()
    q = S.n_bins.to_numpy().astype(float)
    active = lab == 4
    glm_rows, grid_rows, slope_rows, other_rows, mirror_rows, elem_rows = [], [], [], [], [], []
    base = A.BAL
    for p in A.PAIRS:
        X = A.covariates(p, heldout=True)
        X["ov_up"] = (ovl == 1).astype(float)
        X["ov_down"] = (ovl == 2).astype(float)
        X["ov_inv"] = (ovl == 3).astype(float)
        for model, cols in [("a_overlay+cov", ["ov_up", "ov_down", "ov_inv"] + base),
                            ("a0_overlay_only", ["ov_up", "ov_down", "ov_inv"]),
                            ("b_ubchange+cov_noAcChange", ["ub_change"] + [c for c in base if c != "ac_change"]),
                            ("c_ubchange+acchange+cov", ["ub_change"] + base),
                            ("d_overlay+ubchange+cov", ["ov_up", "ov_down", "ov_inv", "ub_change"] + base),
                            ("e_acchange_only+cov_noUb", [c for c in base if c != "ub_ctrl"])]:
            for r in glm_pair(p, X, cols, active):
                r["model"] = model
                glm_rows.append(r)
        # 2-D grid on ub change x ac change, active territory quintiles (common cuts across pairs would
        # differ because covariates are held out per pair; cuts are per pair)
        ub, ac = X.ub_change.to_numpy(), X.ac_change.to_numpy()
        a_idx = np.flatnonzero(active)
        cu = tw_quantile_cuts(ub[a_idx], q[a_idx], 5)
        ca = tw_quantile_cuts(ac[a_idx], q[a_idx], 5)
        bu = np.searchsorted(cu, ub[a_idx], side="right")
        ba = np.searchsorted(ca, ac[a_idx], side="right")
        for i in range(5):
            for j in range(5):
                idx = a_idx[(bu == i) & (ba == j)]
                if idx.size == 0:
                    continue
                grid_rows.append(dict(pair=p, ub_q=i + 1, ac_q=j + 1, n_seg=int(idx.size), bp=int(q[idx].sum() * 50),
                                      frac_ub_up_bp=float(q[idx][ovl[idx] == 1].sum() / q[idx].sum()),
                                      mean_ub_change=A.wmean(ub[idx], q[idx]), mean_ac_change=A.wmean(ac[idx], q[idx]),
                                      me3_effect=share_effect(p, idx)))
        # within each ub-change quintile: top vs bottom ac-change quintile
        for i in range(5):
            lo = a_idx[(bu == i) & (ba == 0)]
            hi = a_idx[(bu == i) & (ba == 4)]
            slope_rows.append(dict(pair=p, ub_q=i + 1, me3_ac_loss_q1=share_effect(p, lo), me3_ac_gain_q5=share_effect(p, hi),
                                   ac_loss_minus_gain=share_effect(p, lo) - share_effect(p, hi)))
        for i in range(5):
            # converse: within ac-change quintile, top vs bottom ub-change quintile
            lo = a_idx[(ba == i) & (bu == 0)]
            hi = a_idx[(ba == i) & (bu == 4)]
            slope_rows.append(dict(pair=p, ac_q=i + 1, me3_ub_gain_q5=share_effect(p, hi), me3_ub_loss_q1=share_effect(p, lo),
                                   ub_gain_minus_loss=share_effect(p, hi) - share_effect(p, lo)))
        # discriminating check: ub-up territory in each class, with held-out ac/ub level and change
        for cname, code in [("quiet_inter", 0), ("quiet_genic", 1), ("flank", 2), ("ub_other", 3), ("active", 4)]:
            for oname, oc in [("up", 1), ("none", 0), ("invariant", 3)]:
                idx = np.flatnonzero((lab == code) & (ovl == oc))
                rec = dict(pair=p, cls=cname, overlay=oname, n_seg=int(idx.size), bp=int(q[idx].sum() * 50),
                           me3_effect=share_effect(p, idx))
                for c in ["ac_ctrl", "ac_change", "ub_ctrl", "ub_change", "me3_ctrl_adult_other", "me3_ctrl_p12", "k4_ctrl"]:
                    rec[c] = A.wmean(X[c].to_numpy()[idx], q[idx])
                # count-weighted ac change (weights = pooled ac control counts), robust to the pseudocount on tiny segments
                acl = A.libs("H3K27ac", "adult", "ctrl", (A.pair_info(p)[2],))
                aml = A.libs("H3K27ac", "adult", "mut", (A.pair_info(p)[2],))
                mc = np.mean([CNT[n][idx].sum() / TOT[n] for n in aml])
                cc = np.mean([CNT[n][idx].sum() / TOT[n] for n in acl])
                rec["ac_change_aggregate"] = float(np.log2(mc / cc))
                ubc = A.libs("H2AK119ub", "adult", "ctrl", (A.pair_info(p)[2],))
                ubm = A.libs("H2AK119ub", "adult", "mut", (A.pair_info(p)[2],))
                rec["ub_change_aggregate"] = float(np.log2(np.mean([CNT[n][idx].sum() / TOT[n] for n in ubm]) /
                                                           np.mean([CNT[n][idx].sum() / TOT[n] for n in ubc])))
                rec["ac_ctrl_enrichment_aggregate"] = float(np.log2(cc / (q[idx].sum() / A.TOTAL_BINS)))
                other_rows.append(rec)
        # mirror: no-call and invariant active bins split by held-out ac change (fixed thresholds)
        for oname, oc in [("none", 0), ("invariant", 3), ("up", 1)]:
            for lab_t, lo_, hi_ in [("ac<=-0.5", -np.inf, -0.5), ("-0.5<ac<=-0.2", -0.5, -0.2), ("-0.2<ac<=0.2", -0.2, 0.2),
                                    ("ac>0.2", 0.2, np.inf)]:
                idx = np.flatnonzero(active & (ovl == oc) & (ac > lo_) & (ac <= hi_))
                mirror_rows.append(dict(pair=p, overlay=oname, ac_bin=lab_t, n_seg=int(idx.size), bp=int(q[idx].sum() * 50),
                                        mean_ub_change=A.wmean(ub[idx], q[idx]) if idx.size else np.nan,
                                        me3_effect=share_effect(p, idx) if idx.size else np.nan))
        # element level: aggregate active segments per element
        el = S.element.to_numpy()
        a = active & (el >= 0)
        E = pd.DataFrame({"element": el[a], "up": (ovl[a] == 1) * q[a], "anycall": (ovl[a] > 0) * q[a], "q": q[a],
                          "M": CNT[A.pair_info(p)[1]][a], "C": CNT[A.pair_info(p)[0]][a]}).groupby("element").sum()
        cl, ml, d = A.pair_info(p)
        up_el = E[E.up > 0]
        none_el = E[E.anycall == 0]
        e_up = np.log2((up_el.M.sum() / TOT[ml]) / (up_el.C.sum() / TOT[cl]))
        e_none = np.log2((none_el.M.sum() / TOT[ml]) / (none_el.C.sum() / TOT[cl]))
        elem_rows.append(dict(pair=p, n_up_elements=len(up_el), n_none_elements=len(none_el), E_up=e_up, E_none=e_none,
                              excess=e_up - e_none))
        print("pair", p, "done", flush=True)
    G = pd.DataFrame(glm_rows)
    G.to_csv(RES / "glm_coefficients.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(grid_rows).to_csv(RES / "grid_ub_x_ac.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(slope_rows).to_csv(RES / "within_strata_contrasts.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(other_rows).to_csv(RES / "ubup_by_class.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(mirror_rows).to_csv(RES / "mirror_ac_change.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(elem_rows).to_csv(RES / "element_level.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    key = G[G.term.isin(["ov_up", "ov_inv", "ub_change", "ac_change", "ac_ctrl", "me3_ctrl_adult_other", "me3_ctrl_p12"])]
    print(key.pivot_table(index=["model", "term"], columns="pair", values="coef_log2_per_sd").round(3).to_string())


def reliability():
    """Split-half correlation of ub change and ac change on active segments, disjoint dates."""
    q = S.n_bins.to_numpy().astype(float)
    a = np.flatnonzero(S.lab.to_numpy() == 4)
    out = []
    splits = {"H2AK119ub": (["2023-09-27", "2024-01-03"], ["2024-07-25", "2025-05-14"]),
              "H3K27ac": (["2024-01-03", "2025-04-01"], ["2024-08-12"])}
    for assay, (d1, d2) in splits.items():
        c1 = A.change(A.libs(assay, "adult", "mut", include_dates=d1), A.libs(assay, "adult", "ctrl", include_dates=d1))[a]
        c2 = A.change(A.libs(assay, "adult", "mut", include_dates=d2), A.libs(assay, "adult", "ctrl", include_dates=d2))[a]
        for wname, w in [("territory", q[a]), ("unweighted", np.ones(a.size))]:
            mx, my = A.wmean(c1, w), A.wmean(c2, w)
            r = np.sum(w * (c1 - mx) * (c2 - my)) / np.sqrt(np.sum(w * (c1 - mx) ** 2) * np.sum(w * (c2 - my) ** 2))
            out.append(dict(assay=assay, split1=";".join(d1), split2=";".join(d2), weight=wname, r=float(r), n_seg=int(a.size)))
        big = q[a] >= 20  # segments >= 1 kb
        r = np.corrcoef(c1[big], c2[big])[0, 1]
        out.append(dict(assay=assay, split1=";".join(d1), split2=";".join(d2), weight="segments>=1kb", r=float(r),
                        n_seg=int(big.sum())))
    R = pd.DataFrame(out)
    R.to_csv(RES / "change_reliability.tsv", sep="\t", index=False, float_format="%.4f")
    print(R.to_string())


if __name__ == "__main__":
    reliability()
    main()
