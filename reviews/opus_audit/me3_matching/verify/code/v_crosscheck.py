# research/reviews/opus_audit/me3_matching/verify/code/v_crosscheck.py
"""Separate unit effects from method effects between the auditor's and the verifier's adjusted estimates.

(a) Verifier's subclassification applied to the AUDITOR's segments, counts and held-out covariates
    (read-only from /data2/codex/work/scratch/opus_audit/me3_matching/).
(b) Verifier's own entropy-balancing implementation (first and second moments, ATT, territory
    weights) applied to the VERIFIER's units and covariates (no H3K4me3/composition terms available).
Both for M1 (active ub-up vs none / invariant) and the converse (H3K27ac loss <= -0.5 vs |change| <= 0.2).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v_analysis as V  # noqa: E402  (verifier units, counts, covariates)

AUD = Path("/data2/codex/work/scratch/opus_audit/me3_matching")
AUD_MAN = Path("/data2/codex/research/reviews/opus_audit/me3_matching/manifests/libraries.tsv")
RES = V.RES


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def tq_cuts(x, q, k):
    o = np.argsort(x)
    cw = np.cumsum(q[o]) / q.sum()
    return np.array([x[o][min(np.searchsorted(cw, j / k), x.size - 1)] for j in range(1, k)])


def strat_weights(X, q, t_idx, c_idx, spec):
    kt = np.zeros(t_idx.size, np.int64)
    kc = np.zeros(c_idx.size, np.int64)
    for col, k in spec:
        cuts = tq_cuts(X[col].to_numpy()[t_idx], q[t_idx], k)
        kt = kt * k + np.searchsorted(cuts, X[col].to_numpy()[t_idx], side="right")
        kc = kc * k + np.searchsorted(cuts, X[col].to_numpy()[c_idx], side="right")
    tt = pd.Series(q[t_idx]).groupby(kt).sum()
    tc = pd.Series(q[c_idx]).groupby(kc).sum()
    common = tt.index.intersection(tc.index)
    keep_t = np.isin(kt, common)
    wc = pd.Series(kc).map(tt[common] / tc[common]).fillna(0.0).to_numpy()
    return wc, keep_t


def ebal(Z, q, target):
    """ATT entropy balancing on territory base weights q; returns per-unit count multipliers."""
    mu, sd = Z.mean(0), Z.std(0)
    sd[sd == 0] = 1
    A = (Z - mu) / sd - (target - mu) / sd
    lq = np.log(q)

    def f(lam):
        e = lq + A @ lam
        m = e.max()
        w = np.exp(e - m)
        return m + np.log(w.sum()), (A * w[:, None]).sum(0) / w.sum()

    r = minimize(f, np.zeros(A.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 5000, "gtol": 1e-10})
    e = lq + A @ r.x
    w = np.exp(e - e.max())
    w /= w.sum()
    gap = np.abs((A * w[:, None]).sum(0)).max()
    return w / q, gap, w.sum() ** 2 / np.sum(w ** 2)


def er(Mv, Cv, NM, NC, idx, w=None):
    w = np.ones(idx.size) if w is None else w
    return np.log2((np.sum(w * Mv[idx]) / NM) / (np.sum(w * Cv[idx]) / NC))


def part_a():
    S = pd.read_parquet(AUD / "segments.parquet", columns=["n_bins", "lab", "ovl"])
    man = pd.read_csv(AUD_MAN, sep="\t", dtype=str)
    me3 = man[(man.assay == "H3K27me3") & (man.stage == "adult")]
    rows = []
    for p in [1, 2, 3, 4]:
        cl = me3[me3.library == f"H3K27me3LateCtrl{p}"].library.iloc[0]
        ml = me3[me3.library == f"H3K27me3LateMut{p}"].library.iloc[0]
        Cv = np.load(AUD / f"counts/{cl}.npy").astype(float)
        Mv = np.load(AUD / f"counts/{ml}.npy").astype(float)
        NC, NM = Cv.sum(), Mv.sum()
        Xa = pd.read_parquet(AUD / f"covariates_active_pair{p}.parquet").set_index("seg")
        # positions within the active subset
        seg = Xa.index.to_numpy()
        q = S.n_bins.to_numpy()[seg].astype(float)
        ovl = S.ovl.to_numpy()[seg]
        Mv, Cv = Mv[seg], Cv[seg]
        X = Xa.reset_index(drop=True).rename(columns={"ac_change": "ac_chg", "ac_ctrl": "ac_lvl", "ub_ctrl": "ub_lvl",
                                                      "ub_change": "ub_chg", "log2_width": "width", "me3_ctrl_p12": "me3_p12"})
        up, none, inv = np.flatnonzero(ovl == 1), np.flatnonzero(ovl == 0), np.flatnonzero(ovl == 3)
        full = [("ac_chg", 5), ("ac_lvl", 3), ("ub_lvl", 3), ("width", 3), ("me3_p12", 3)]
        for cname, c_idx in [("none", none), ("invariant", inv)]:
            for sname, spec in [("ac_chg5", [("ac_chg", 5)]), ("full5x3x3x3x3", full)]:
                wc, keep = strat_weights(X, q, up, c_idx, spec)
                rows.append(dict(part="a_auditor_segments_verifier_strat", pair=p, contrast=f"up-vs-{cname}", spec=sname,
                                 raw=er(Mv, Cv, NM, NC, up) - er(Mv, Cv, NM, NC, c_idx),
                                 adj=er(Mv, Cv, NM, NC, up[keep]) - er(Mv, Cv, NM, NC, c_idx, wc),
                                 kept=q[up][keep].sum() / q[up].sum()))
        ac = X.ac_chg.to_numpy()
        for gname, gsel in [("all_active", np.ones(len(X), bool)), ("invariant", ovl == 3)]:
            t_idx, c_idx = np.flatnonzero(gsel & (ac <= -0.5)), np.flatnonzero(gsel & (np.abs(ac) <= 0.2))
            for sname, spec in [("ub_chg5", [("ub_chg", 5)]),
                                ("ub_chg5_ublvl3_aclvl3_width3_me3p12_3", [("ub_chg", 5), ("ub_lvl", 3), ("ac_lvl", 3), ("width", 3), ("me3_p12", 3)]),
                                ("ub_chg10_ublvl3_aclvl3", [("ub_chg", 10), ("ub_lvl", 3), ("ac_lvl", 3)])]:
                wc, keep = strat_weights(X, q, t_idx, c_idx, spec)
                rows.append(dict(part="a_auditor_segments_verifier_strat", pair=p, contrast=f"converse:{gname}", spec=sname,
                                 raw=er(Mv, Cv, NM, NC, t_idx) - er(Mv, Cv, NM, NC, c_idx),
                                 adj=er(Mv, Cv, NM, NC, t_idx[keep]) - er(Mv, Cv, NM, NC, c_idx, wc),
                                 kept=q[t_idx][keep].sum() / q[t_idx].sum()))
        log("part a pair", p, "done")
    return rows


def part_b():
    rows = []
    q_all = V.Q
    for p in V.PAIRS:
        cl, ml, d = V.pair(p)
        Mv, Cv, NM, NC = V.CNT[ml], V.CNT[cl], V.TOT[ml], V.TOT[cl]
        X = V.covariates(p)
        a = np.flatnonzero(V.ACT)
        up, none, inv = a[V.OVL[a] == 1], a[V.OVL[a] == 0], a[V.OVL[a] == 3]
        base = ["width", "ac_lvl", "ub_lvl", "me3_p12", "me3_adult_other"]

        def Zof(idx, cols):
            Z = X[cols].to_numpy()[idx]
            return np.column_stack([Z, Z ** 2])
        for cname, c_idx in [("none", none), ("invariant", inv)]:
            cols = base + ["ac_chg"]
            tgt = (Zof(up, cols) * q_all[up][:, None]).sum(0) / q_all[up].sum()
            mult, gap, ess = ebal(Zof(c_idx, cols), q_all[c_idx], tgt)
            wterr = mult * q_all[c_idx]
            rows.append(dict(part="b_verifier_units_verifier_ebal", pair=p, contrast=f"up-vs-{cname}", spec="ebal_m1m2",
                             raw=er(Mv, Cv, NM, NC, up) - er(Mv, Cv, NM, NC, c_idx),
                             adj=er(Mv, Cv, NM, NC, up) - er(Mv, Cv, NM, NC, c_idx, mult), kept=1.0, gap=gap, ess=ess,
                             ub_chg_comp=np.sum(wterr * X.ub_chg.to_numpy()[c_idx]) / wterr.sum()))
        ac = X.ac_chg.to_numpy()
        for gname, gsel in [("all_active", V.ACT), ("invariant", V.ACT & (V.OVL == 3))]:
            t_idx, c_idx = np.flatnonzero(gsel & (ac <= -0.5)), np.flatnonzero(gsel & (np.abs(ac) <= 0.2))
            cols = base + ["ub_chg"]
            tgt = (Zof(t_idx, cols) * q_all[t_idx][:, None]).sum(0) / q_all[t_idx].sum()
            mult, gap, ess = ebal(Zof(c_idx, cols), q_all[c_idx], tgt)
            rows.append(dict(part="b_verifier_units_verifier_ebal", pair=p, contrast=f"converse:{gname}", spec="ebal_m1m2",
                             raw=er(Mv, Cv, NM, NC, t_idx) - er(Mv, Cv, NM, NC, c_idx),
                             adj=er(Mv, Cv, NM, NC, t_idx) - er(Mv, Cv, NM, NC, c_idx, mult), kept=1.0, gap=gap, ess=ess))
        log("part b pair", p, "done")
    return rows


def main():
    R = pd.DataFrame(part_a() + part_b())
    R.to_csv(RES / "v_crosscheck.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    log("\n" + R.pivot_table(index=["part", "contrast", "spec"], columns="pair", values="adj").assign(
        mean=lambda d: d.mean(1)).round(3).to_string())
    log("\nraw\n" + R.pivot_table(index=["part", "contrast", "spec"], columns="pair", values="raw").round(3).to_string())
    if "gap" in R:
        log("\nebal diagnostics\n" + R[R.part.str.startswith("b")][["pair", "contrast", "gap", "ess", "ub_chg_comp"]].round(4).to_string())


if __name__ == "__main__":
    main()
