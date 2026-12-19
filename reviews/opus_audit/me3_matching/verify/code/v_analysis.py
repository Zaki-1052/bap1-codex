# research/reviews/opus_audit/me3_matching/verify/code/v_analysis.py
"""Independent verification of the me3_matching audit (findings M1, M2, M5 and key numbers).

Uses the verifier's own units (v_units_counts.py: active runs of constant DiffBind overlay, not split
by the H3K27ac-peak bit) and its own counts. Methods differ from the auditor's on purpose:
  * adjustment by subclassification on treated-territory quantiles (ratio-of-sums ATT), with
    increasing sets of strata, instead of entropy balancing;
  * binomial GLMs with natural cubic splines (patsy cr, df 4) instead of linear + squares;
  * pseudocount = 1 fragment at the mean depth of the libraries pooled (auditor: 0.5 at median).
Covariates for each H3K27me3 pair use only libraries from other collection dates (adult H3K27ac,
adult H2AK119ub, adult control H3K27me3) plus P12 control H3K27me3 (other animals).
Outcome per weighted group g: E_g = log2[(sum w M / N_M) / (sum w C / N_C)], O1's share ratio.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import dmatrix

HERE = Path(__file__).resolve().parents[1]
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching_verify")
RES = HERE / "results"
LIB = pd.read_csv(RES / "v_libraries.tsv", sep="\t", dtype=str)
U = pd.read_parquet(SCR / "units.parquet")
CNT = {r.library: np.load(SCR / "counts" / f"{r.library}.npy").astype(float) for r in LIB.itertuples()}
TOT = {k: v.sum() for k, v in CNT.items()}
Q = U.n_bins.to_numpy().astype(float)
TOTAL_BINS = Q.sum()
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = {"none": 0, "up": 1, "down": 2, "invariant": 3}
ACT = (U.kind == "active_run").to_numpy()
OVL = U.ovl.to_numpy()
CHR = U.chrom.to_numpy()


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def libs(assay, stage, genotype, exclude_date=None):
    s = LIB[(LIB.assay == assay) & (LIB.stage == stage) & (LIB.genotype == genotype)]
    if exclude_date is not None:
        s = s[s.date != exclude_date]
    if s.empty:
        raise RuntimeError(f"no libraries {assay} {stage} {genotype} != {exclude_date}")
    return list(s.library)


def pooled_cpm(names):
    return np.mean([CNT[n] / TOT[n] * 1e6 for n in names], axis=0)


def pc(names):
    return 1.0 / np.mean([TOT[n] for n in names]) * 1e6


def dens(names):
    return np.log2((pooled_cpm(names) + pc(names)) / (Q / TOTAL_BINS * 1e6))


def chg(mut, ctrl):
    p = pc(mut + ctrl)
    return np.log2((pooled_cpm(mut) + p) / (pooled_cpm(ctrl) + p))


ME3 = LIB[(LIB.assay == "H3K27me3") & (LIB.stage == "adult")]
PAIRS = sorted(ME3.number.unique())


def pair(p):
    s = ME3[ME3.number == p]
    c, m = s[s.genotype == "ctrl"].iloc[0], s[s.genotype == "mut"].iloc[0]
    if c.date != m.date:
        raise RuntimeError("pair dates differ")
    return c.library, m.library, c.date


def covariates(p):
    cl, ml, d = pair(p)
    X = pd.DataFrame(index=U.index)
    X["width"] = np.log2(Q * 50)
    X["ac_lvl"] = dens(libs("H3K27ac", "adult", "ctrl", d))
    X["ac_chg"] = chg(libs("H3K27ac", "adult", "mut", d), libs("H3K27ac", "adult", "ctrl", d))
    X["ub_lvl"] = dens(libs("H2AK119ub", "adult", "ctrl", d))
    X["ub_chg"] = chg(libs("H2AK119ub", "adult", "mut", d), libs("H2AK119ub", "adult", "ctrl", d))
    X["me3_p12"] = dens(libs("H3K27me3", "P12", "ctrl"))
    X["me3_adult_other"] = dens([n for n in ME3[(ME3.genotype == "ctrl") & (ME3.date != d)].library])
    return X


def E(p, idx, w=None):
    cl, ml, d = pair(p)
    w = np.ones(idx.size) if w is None else w
    return np.log2((np.sum(w * CNT[ml][idx]) / TOT[ml]) / (np.sum(w * CNT[cl][idx]) / TOT[cl]))


def tq_cuts(x, q, k):
    o = np.argsort(x)
    cw = np.cumsum(q[o]) / q.sum()
    return np.array([x[o][min(np.searchsorted(cw, j / k), x.size - 1)] for j in range(1, k)])


def strat_att(p, X, t_idx, c_idx, spec):
    """spec: list of (covariate, n_quantiles). Strata cut on treated-territory quantiles.
    Returns adjusted excess (ratio of sums, comparator territory reweighted to treated), kept fraction,
    comparator ESS (territory weights), weighted comparator ub change."""
    kt = np.zeros(t_idx.size, np.int64)
    kc = np.zeros(c_idx.size, np.int64)
    for col, k in spec:
        cuts = tq_cuts(X[col].to_numpy()[t_idx], Q[t_idx], k)
        kt = kt * k + np.searchsorted(cuts, X[col].to_numpy()[t_idx], side="right")
        kc = kc * k + np.searchsorted(cuts, X[col].to_numpy()[c_idx], side="right")
    tt = pd.Series(Q[t_idx]).groupby(kt).sum()
    tc = pd.Series(Q[c_idx]).groupby(kc).sum()
    common = tt.index.intersection(tc.index)
    keep_t = np.isin(kt, common)
    ratio = (tt[common] / tc[common])
    wc = pd.Series(kc).map(ratio).fillna(0.0).to_numpy()
    et = E(p, t_idx[keep_t])
    ec = E(p, c_idx, wc)
    wterr = wc * Q[c_idx]
    ess = wterr.sum() ** 2 / np.sum(wterr ** 2)
    ubc = np.sum(wterr * X.ub_chg.to_numpy()[c_idx]) / wterr.sum()
    ubt = np.sum(Q[t_idx][keep_t] * X.ub_chg.to_numpy()[t_idx][keep_t]) / Q[t_idx][keep_t].sum()
    acc = np.sum(wterr * X.ac_chg.to_numpy()[c_idx]) / wterr.sum()
    act = np.sum(Q[t_idx][keep_t] * X.ac_chg.to_numpy()[t_idx][keep_t]) / Q[t_idx][keep_t].sum()
    return dict(excess=et - ec, kept=Q[t_idx][keep_t].sum() / Q[t_idx].sum(), n_strata=len(common), ess_comp=ess,
                ub_chg_treated=ubt, ub_chg_comp=ubc, ac_chg_treated=act, ac_chg_comp=acc)


def spline_terms(cols, df=4):
    return " + ".join(f"cr({c}, df={df})" for c in cols)


def glm(p, X, idx, linear, splines):
    cl, ml, d = pair(p)
    y1, y0 = CNT[ml][idx], CNT[cl][idx]
    keep = (y1 + y0) > 0
    Xi = X.iloc[idx][keep]
    # intercept + centred natural cubic spline bases (patsy applies the centring constraint with an intercept)
    Z = dmatrix(("1 + " + spline_terms(splines)) if splines else "1", Xi, return_type="dataframe")
    for c in linear:
        Z[c] = Xi[c].to_numpy()
    if "Intercept" not in Z.columns:
        Z = sm.add_constant(Z, has_constant="add")
    off = np.full(keep.sum(), np.log(TOT[ml] / TOT[cl]))
    fit = sm.GLM(np.column_stack([y1[keep], y0[keep]]), Z, family=sm.families.Binomial(), offset=off).fit(
        cov_type="cluster", cov_kwds={"groups": CHR[idx][keep]})
    return {c: (fit.params[c] / np.log(2), fit.bse[c] / np.log(2)) for c in linear}, int(keep.sum())


def main():
    out = {"raw": [], "strat": [], "glm": [], "converse": [], "classes": []}
    a_up = np.flatnonzero(ACT & (OVL == 1))
    a_none = np.flatnonzero(ACT & (OVL == 0))
    a_inv = np.flatnonzero(ACT & (OVL == 3))
    log("active units up/none/invariant", a_up.size, a_none.size, a_inv.size,
        "Mb", Q[a_up].sum() * 50 / 1e6, Q[a_none].sum() * 50 / 1e6, Q[a_inv].sum() * 50 / 1e6)
    cells = U[U.kind == "cell"]
    for p in PAIRS:
        cl, ml, d = pair(p)
        X = covariates(p)
        X.iloc[np.flatnonzero(ACT)].assign(unit=U.unit[ACT].to_numpy()).to_parquet(SCR / f"v_cov_pair{p}.parquet")
        r = dict(pair=p, date=d, ctrl=cl, mut=ml, N_ctrl=TOT[cl], N_mut=TOT[ml],
                 E_up=E(p, a_up), E_none=E(p, a_none), E_inv=E(p, a_inv))
        r["excess_none"] = r["E_up"] - r["E_none"]
        r["excess_inv"] = r["E_up"] - r["E_inv"]
        out["raw"].append(r)
        log("raw", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
        # class x overlay cells (non-active pooled + active aggregated)
        for li, c in enumerate(CLASSES):
            for o_name, o in [("up", 1), ("none", 0), ("invariant", 3)]:
                if c == "active":
                    idx = np.flatnonzero(ACT & (OVL == o))
                else:
                    idx = cells[(cells.lab == li) & (cells.ovl == o)].index.to_numpy()
                acl, aml = libs("H3K27ac", "adult", "ctrl", d), libs("H3K27ac", "adult", "mut", d)
                cc = np.mean([CNT[n][idx].sum() / TOT[n] for n in acl])
                mc = np.mean([CNT[n][idx].sum() / TOT[n] for n in aml])
                out["classes"].append(dict(pair=p, cls=c, overlay=o_name, bp=Q[idx].sum() * 50, me3_E=E(p, idx),
                                           ac_ctrl_enrich_log2=np.log2(cc / (Q[idx].sum() / TOTAL_BINS)),
                                           ac_chg_aggregate=np.log2(mc / cc)))
        # subclassification, up vs none and up vs invariant
        specs = {
            "ac_chg5": [("ac_chg", 5)],
            "ac_chg5_aclvl3": [("ac_chg", 5), ("ac_lvl", 3)],
            "ac_chg5_aclvl3_ublvl3": [("ac_chg", 5), ("ac_lvl", 3), ("ub_lvl", 3)],
            "full5x3x3x3x3": [("ac_chg", 5), ("ac_lvl", 3), ("ub_lvl", 3), ("width", 3), ("me3_p12", 3)],
            "nonac_ublvl3_width3_me3p12_3_me3adult3": [("ub_lvl", 3), ("width", 3), ("me3_p12", 3), ("me3_adult_other", 3)],
        }
        for cname, c_idx in [("none", a_none), ("invariant", a_inv)]:
            for sname, spec in specs.items():
                s = strat_att(p, X, a_up, c_idx, spec)
                s.update(pair=p, comparator=cname, spec=sname)
                out["strat"].append(s)
                log("strat", p, cname, sname, round(s["excess"], 3), "kept", round(s["kept"], 3),
                    "ess", round(s["ess_comp"], 1), "ub_chg comp", round(s["ub_chg_comp"], 3), "treated", round(s["ub_chg_treated"], 3))
        # GLMs on all active units with spline covariates
        X["ov_up"] = (OVL == 1).astype(float)
        X["ov_down"] = (OVL == 2).astype(float)
        X["ov_inv"] = (OVL == 3).astype(float)
        a_all = np.flatnonzero(ACT)
        sp_all = ["ac_lvl", "ac_chg", "ub_lvl", "width", "me3_p12", "me3_adult_other"]
        for mname, lin, spl in [
            ("indicators_only", ["ov_up", "ov_down", "ov_inv"], []),
            ("indicators+splines(ac_lvl,ac_chg,ub_lvl,width,me3)", ["ov_up", "ov_down", "ov_inv"], sp_all),
            ("indicators+splines(no ac)", ["ov_up", "ov_down", "ov_inv"], ["ub_lvl", "width", "me3_p12", "me3_adult_other"]),
            ("ub_chg+ac_chg linear+splines(ac_lvl,ub_lvl,width,me3)", ["ub_chg", "ac_chg"], ["ac_lvl", "ub_lvl", "width", "me3_p12", "me3_adult_other"]),
            ("ub_chg linear+splines(ac_lvl,ub_lvl,width,me3)", ["ub_chg"], ["ac_lvl", "ub_lvl", "width", "me3_p12", "me3_adult_other"]),
            ("ac_chg linear+splines(ac_lvl,ub_lvl,width,me3)", ["ac_chg"], ["ac_lvl", "ub_lvl", "width", "me3_p12", "me3_adult_other"]),
        ]:
            coefs, n = glm(p, X, a_all, lin, spl)
            for c, (b, se) in coefs.items():
                out["glm"].append(dict(pair=p, model=mname, term=c, coef_log2=b, se_log2=se, n_units=n))
            log("glm", p, mname, {c: round(v[0], 3) for c, v in coefs.items()})
        # converse: ac loss (<= -0.5) vs stable (|ac| <= 0.2) within groups, raw and stratified on ub change
        ac = X.ac_chg.to_numpy()
        for gname, gsel in [("all_active", ACT), ("invariant", ACT & (OVL == 3)), ("none", ACT & (OVL == 0)),
                            ("up", ACT & (OVL == 1))]:
            t_idx = np.flatnonzero(gsel & (ac <= -0.5))
            c_idx = np.flatnonzero(gsel & (np.abs(ac) <= 0.2))
            raw = E(p, t_idx) - E(p, c_idx)
            for sname, spec in [("ub_chg5", [("ub_chg", 5)]),
                                ("ub_chg5_ublvl3_aclvl3_width3", [("ub_chg", 5), ("ub_lvl", 3), ("ac_lvl", 3), ("width", 3)]),
                                ("ub_chg5_ublvl3_aclvl3_width3_me3p12_3", [("ub_chg", 5), ("ub_lvl", 3), ("ac_lvl", 3), ("width", 3), ("me3_p12", 3)])]:
                s = strat_att(p, X, t_idx, c_idx, spec)
                s.update(pair=p, group=gname, spec=sname, excess_raw=raw, n_t=t_idx.size, n_c=c_idx.size,
                         bp_t=Q[t_idx].sum() * 50)
                out["converse"].append(s)
                log("converse", p, gname, sname, "raw", round(raw, 3), "adj", round(s["excess"], 3), "kept", round(s["kept"], 3),
                    "ub t/c", round(s["ub_chg_treated"], 3), round(s["ub_chg_comp"], 3), "ac t/c", round(s["ac_chg_treated"], 3), round(s["ac_chg_comp"], 3))
        # Cre-artifact exclusion sensitivity of the raw excess (chr8:30-43 Mb, chr8 insertion, chr6 Atoh1)
        b0, b1 = U.b0.to_numpy() * 50, U.b1.to_numpy() * 50
        bad = ((CHR == 8) & (b1 > 30_000_000) & (b0 < 43_000_000)) | ((CHR == 8) & (b1 > 49_660_000) & (b0 < 49_835_000)) | \
              ((CHR == 6) & (b1 > 64_725_000) & (b0 < 64_735_000))
        up2, none2, inv2 = a_up[~bad[a_up]], a_none[~bad[a_none]], a_inv[~bad[a_inv]]
        out["raw"][-1]["excess_none_noCre"] = E(p, up2) - E(p, none2)
        out["raw"][-1]["excess_inv_noCre"] = E(p, up2) - E(p, inv2)
    for k, v in out.items():
        pd.DataFrame(v).to_csv(RES / f"v_{k}.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    R = pd.DataFrame(out["raw"])
    log("RAW\n" + R.round(4).to_string())
    S = pd.DataFrame(out["strat"])
    log("STRAT\n" + S.pivot_table(index=["comparator", "spec"], columns="pair", values="excess").assign(
        mean=lambda d: d.mean(1)).round(3).to_string())
    G = pd.DataFrame(out["glm"])
    log("GLM\n" + G.pivot_table(index=["model", "term"], columns="pair", values="coef_log2").assign(
        mean=lambda d: d.mean(1)).round(3).to_string())
    C = pd.DataFrame(out["converse"])
    log("CONVERSE\n" + C.pivot_table(index=["group", "spec"], columns="pair", values=["excess_raw", "excess"]).round(3).to_string())


if __name__ == "__main__":
    main()
