# research/reviews/opus_audit/me3_matching/code/analysis.py
"""me3_matching audit: does the extra adult H3K27me3 share gain at active bins inside DiffBind
H2AK119ub-up peaks survive adjustment for acetylation level/loss, width, starting H3K27me3,
control H2AK119ub and promoter composition?

Unit: segments from build_segments.py (maximal runs of 50 bp bins with constant class, overlay and
control-H3K27ac bit). Segment sums reproduce O1's class x overlay cells exactly (reproduce.py).
Outcome per adult H3K27me3 pair p (ctrl/mut libraries of one numbered pair):
    E_g = log2( (sum_{i in g} w_i M_i / N_M) / (sum_{i in g} w_i C_i / N_C) )
with M_i, C_i the mutant and control fragment counts and N the readable totals, i.e. O1's share
ratio for a (weighted) group. The excess is E_up - E_comparator. Weights w_i re-weight comparator
territory to the treated covariate distribution (ATT), never using the outcome libraries.

Covariates are computed for each pair from libraries that share no collection date with that
pair (held-out): adult H3K27ac level and change, adult H2AK119ub level and change, adult H3K4me3
level, adult control H3K27me3 density (other dates' controls), P12 control H3K27me3 density.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parents[1]
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching")
RES = HERE / "results"
RNG = np.random.default_rng(20261219)

M = pd.read_csv(HERE / "manifests/libraries.tsv", sep="\t", dtype=str)
S = pd.read_parquet(SCR / "segments.parquet")
TOTAL_BINS = int(S.n_bins.sum())
CHROM = S.chrom.str.replace("chr", "").astype(int).to_numpy()


def load_counts():
    cnt, tot = {}, {}
    for r in M.itertuples():
        cnt[r.library] = np.load(SCR / f"counts/{r.library}.npy").astype(np.float64)
        tot[r.library] = float(pd.read_csv(SCR / f"counts/{r.library}.summary.tsv", sep="\t").readable_total.iloc[0])
        if abs(cnt[r.library].sum() - tot[r.library]) > 0.5:
            raise RuntimeError(f"{r.library}: segment counts do not sum to readable total")
    return cnt, tot


CNT, TOT = load_counts()


def libs(assay, stage, genotype, exclude_dates=(), include_dates=None):
    sel = M[(M.assay == assay) & (M.stage == stage) & (M.genotype == genotype) & (~M.date.isin(exclude_dates))]
    if include_dates is not None:
        sel = sel[sel.date.isin(include_dates)]
    if sel.empty:
        raise RuntimeError(f"no libraries for {assay} {stage} {genotype} excluding {exclude_dates}")
    return list(sel.library)


def mean_cpm(names):
    return np.mean([CNT[n] / TOT[n] * 1e6 for n in names], axis=0)


def pseudo(names):
    """Half a fragment at the median library depth, in CPM."""
    return 0.5 / np.median([TOT[n] for n in names]) * 1e6


def density(names):
    terr = S.n_bins.to_numpy() / TOTAL_BINS * 1e6
    return np.log2((mean_cpm(names) + pseudo(names)) / terr)


def change(mut, ctrl):
    ps = pseudo(mut + ctrl)
    return np.log2((mean_cpm(mut) + ps) / (mean_cpm(ctrl) + ps))


ME3 = M[(M.assay == "H3K27me3") & (M.stage == "adult")].copy()
ME3["pair"] = ME3.library.str[-1].astype(int)
PAIRS = sorted(ME3.pair.unique())


def pair_info(p):
    sub = ME3[ME3.pair == p]
    c = sub[sub.genotype == "ctrl"].iloc[0]
    m = sub[sub.genotype == "mut"].iloc[0]
    return c.library, m.library, c.date


def covariates(p, heldout=True):
    """Per-segment covariates for pair p from libraries that do not share its collection date."""
    cl, ml, d = pair_info(p)
    ex = (d,) if heldout else ()
    X = pd.DataFrame(index=S.index)
    X["log2_width"] = np.log2(S.n_bins.to_numpy() * 50)
    X["ac_ctrl"] = density(libs("H3K27ac", "adult", "ctrl", ex))
    X["ac_change"] = change(libs("H3K27ac", "adult", "mut", ex), libs("H3K27ac", "adult", "ctrl", ex))
    X["ub_ctrl"] = density(libs("H2AK119ub", "adult", "ctrl", ex))
    X["ub_change"] = change(libs("H2AK119ub", "adult", "mut", ex), libs("H2AK119ub", "adult", "ctrl", ex))
    X["k4_ctrl"] = density(libs("H3K4me3", "adult", "ctrl", ex))
    # adult control H3K27me3 from other dates only (never the evaluated pair's own control)
    other = list(ME3[(ME3.genotype == "ctrl") & (ME3.date != d)].library)
    X["me3_ctrl_adult_other"] = density(other)
    X["me3_ctrl_p12"] = density(libs("H3K27me3", "P12", "ctrl"))
    X["frac_k4"] = S.frac_k4.to_numpy()
    X["frac_atac"] = S.frac_atac.to_numpy()
    X["frac_ac"] = S.frac_ac.to_numpy()
    # diagnostic only (not balanced on): the evaluated pair's own control density
    X["me3_ctrl_own_diag"] = density([cl])
    return X


BAL = ["log2_width", "ac_ctrl", "ac_change", "ub_ctrl", "k4_ctrl", "me3_ctrl_adult_other", "me3_ctrl_p12",
       "frac_k4", "frac_atac", "frac_ac"]
SQ = ["log2_width", "ac_ctrl", "ac_change", "ub_ctrl", "me3_ctrl_adult_other", "me3_ctrl_p12"]


def design(X, cols, sq):
    D = X[cols].copy()
    for c in sq:
        D[c + "^2"] = X[c] ** 2
    return D


def wmean(x, w):
    return np.sum(w * x) / np.sum(w)


def smd_table(X, t_idx, c_idx, qt, qc, cols):
    out = {}
    for c in cols:
        xt, xc = X[c].to_numpy()[t_idx], X[c].to_numpy()[c_idx]
        mt, mc = wmean(xt, qt), wmean(xc, qc)
        sd = np.sqrt(wmean((xt - mt) ** 2, qt))
        out[c] = (mt - mc) / sd if sd > 0 else np.nan
    return out


def entropy_balance(Dc, qc, target):
    """ATT entropy balancing: weights w_i = q_i exp(lambda . (x_i - target)) / Z so that the q-weighted
    comparator means equal target. Standardizes columns; returns normalized weights and diagnostics."""
    Z = Dc.to_numpy(float)
    mu, sd = Z.mean(0), Z.std(0)
    sd[sd == 0] = 1
    Zs = (Z - mu) / sd
    ts = (np.asarray(target) - mu) / sd
    A = Zs - ts
    lq = np.log(qc)

    def f(lam):
        e = lq + A @ lam
        m = e.max()
        w = np.exp(e - m)
        s = w.sum()
        return m + np.log(s), (A * w[:, None]).sum(0) / s

    res = minimize(lambda l: f(l), np.zeros(A.shape[1]), jac=True, method="BFGS",
                   options={"maxiter": 2000, "gtol": 1e-9})
    e = lq + A @ res.x
    w = np.exp(e - e.max())
    w /= w.sum()
    maxgap = np.abs((A * w[:, None]).sum(0)).max()  # in SD units of the comparator pool
    return w, dict(converged=bool(res.success), max_std_gap=float(maxgap), n_iter=int(res.nit))


def share_ratio(Mc, Cc, w, NM, NC):
    return np.log2((np.sum(w * Mc) / NM) / (np.sum(w * Cc) / NC))


def ess(v):
    return float(v.sum() ** 2 / np.sum(v ** 2))


def cem_weights(X, t_idx, c_idx, qt, qc, cols, nq=3):
    """Coarsened exact matching on treated-territory quantiles; returns comparator weights (territory
    re-weighting) and the treated mask of retained strata."""
    keys_t = np.zeros(t_idx.size, dtype=np.int64)
    keys_c = np.zeros(c_idx.size, dtype=np.int64)
    for c in cols:
        xt = X[c].to_numpy()[t_idx]
        o = np.argsort(xt)
        cw = np.cumsum(qt[o]) / qt.sum()
        cuts = [xt[o][np.searchsorted(cw, k / nq)] for k in range(1, nq)]
        keys_t = keys_t * nq + np.searchsorted(cuts, xt, side="right")
        keys_c = keys_c * nq + np.searchsorted(cuts, X[c].to_numpy()[c_idx], side="right")
    tt = pd.Series(qt).groupby(keys_t).sum()
    tc = pd.Series(qc).groupby(keys_c).sum()
    common = tt.index.intersection(tc.index)
    keep_t = np.isin(keys_t, common)
    ratio = (tt[common] / tc[common])
    wc = np.where(np.isin(keys_c, common), ratio.reindex(keys_c).fillna(0).to_numpy(), 0.0)
    return wc, keep_t, float(qt[keep_t].sum() / qt.sum())


def group_idx(lab, ovl, acbit_only=False):
    sel = (S.lab.to_numpy() == lab) & (S.ovl.to_numpy() == ovl)
    if acbit_only:
        sel &= S.acbit.to_numpy() == 1
    return np.flatnonzero(sel)


def matched_excess(p, X, t_idx, c_idx, Mv, Cv, NM, NC, cols=BAL, sq=SQ, method="ebal"):
    q = S.n_bins.to_numpy().astype(float)
    qt, qc = q[t_idx], q[c_idx]
    e_t = share_ratio(Mv[t_idx], Cv[t_idx], np.ones(t_idx.size), NM, NC)
    e_c_raw = share_ratio(Mv[c_idx], Cv[c_idx], np.ones(c_idx.size), NM, NC)
    diag_cols = cols + ["ub_change", "me3_ctrl_own_diag"]
    out = dict(E_treated=e_t, E_comp_raw=e_c_raw, excess_raw=e_t - e_c_raw, n_t=int(t_idx.size), n_c=int(c_idx.size),
               smd_before=smd_table(X, t_idx, c_idx, qt, qc, diag_cols))
    if method == "ebal":
        D = design(X, cols, sq)
        target = [wmean(D[c].to_numpy()[t_idx], qt) for c in D.columns]
        w, info = entropy_balance(D.iloc[c_idx], qc, target)
        # w is normalized territory mass; per-segment multiplier on counts is w / q
        mult = w / qc
        e_c = share_ratio(Mv[c_idx], Cv[c_idx], mult, NM, NC)
        out.update(info)
        out.update(E_comp_adj=e_c, excess_adj=e_t - e_c, ess_comp=ess(w), treated_kept=1.0,
                   smd_after=smd_table(X, t_idx, c_idx, qt, w, diag_cols))
    else:
        wc, keep_t, frac = cem_weights(X, t_idx, c_idx, qt, qc, method)
        e_t2 = share_ratio(Mv[t_idx][keep_t], Cv[t_idx][keep_t], np.ones(keep_t.sum()), NM, NC)
        e_c = share_ratio(Mv[c_idx], Cv[c_idx], wc, NM, NC)
        out.update(E_treated_kept=e_t2, E_comp_adj=e_c, excess_adj=e_t2 - e_c, ess_comp=ess(wc * qc),
                   treated_kept=frac,
                   smd_after=smd_table(X, t_idx[keep_t], c_idx, qt[keep_t], wc * qc, diag_cols))
    return out


def jackknife(fn):
    """Leave-one-chromosome-out jackknife SEs of a vector-valued fn(mask)."""
    vals = np.array([fn(CHROM != ch) for ch in range(1, 20)], dtype=float)
    n = vals.shape[0]
    return np.sqrt((n - 1) / n * np.sum((vals - vals.mean(0)) ** 2, axis=0))


def main():
    rows, bal_rows, glm_rows = [], [], []
    pairs_X = {}
    for p in PAIRS:
        cl, ml, d = pair_info(p)
        Mv, Cv, NM, NC = CNT[ml], CNT[cl], TOT[ml], TOT[cl]
        X = covariates(p, heldout=True)
        pairs_X[p] = X
        X.assign(seg=S.seg).loc[S.lab == 4].to_parquet(SCR / f"covariates_active_pair{p}.parquet")
        specs = [("active", "up", "none", False), ("active", "up", "invariant", False),
                 ("active_acpeak", "up", "none", True), ("active_acpeak", "up", "invariant", True)]
        ovl_code = {"none": 0, "up": 1, "down": 2, "invariant": 3}
        for name, tg, cg, acb in specs:
            t_idx = group_idx(4, ovl_code[tg], acb)
            c_idx = group_idx(4, ovl_code[cg], acb)
            for method in ["ebal", ["ac_ctrl", "ac_change", "ub_ctrl", "me3_ctrl_adult_other", "log2_width"]]:
                mname = "ebal" if method == "ebal" else "cem3"
                r = matched_excess(p, X, t_idx, c_idx, Mv, Cv, NM, NC, method=method)

                # chromosome jackknife of raw and adjusted excess (weights refitted each time)
                def fn(mask):
                    ti, ci = t_idx[mask[t_idx]], c_idx[mask[c_idx]]
                    rr = matched_excess(p, X, ti, ci, Mv, Cv, NM, NC, method=method)
                    return [rr["excess_raw"], rr["excess_adj"]]
                se_raw, se_adj = jackknife(fn)
                rec = dict(pair=p, date=d, contrast=f"{name}:{tg}-vs-{cg}", method=mname, n_treated=r["n_t"],
                           n_comp=r["n_c"], E_treated=r["E_treated"], E_comp_raw=r["E_comp_raw"],
                           excess_raw=r["excess_raw"], se_raw_jk=se_raw, E_comp_adj=r["E_comp_adj"],
                           excess_adj=r["excess_adj"], se_adj_jk=se_adj, ess_comp=r["ess_comp"],
                           treated_territory_kept=r["treated_kept"], converged=r.get("converged"),
                           max_std_gap=r.get("max_std_gap"))
                if "E_treated_kept" in r:
                    rec["E_treated_kept"] = r["E_treated_kept"]
                rows.append(rec)
                for k in r["smd_before"]:
                    bal_rows.append(dict(pair=p, contrast=rec["contrast"], method=mname, covariate=k,
                                         smd_before=r["smd_before"][k], smd_after=r["smd_after"][k]))
                print(json.dumps({k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else (int(v) if isinstance(v, (np.integer,)) else v)) for k, v in rec.items()}), flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(RES / "matched_excess.tsv", sep="\t", index=False, float_format="%.5g")
    B = pd.DataFrame(bal_rows)
    B.to_csv(RES / "balance.tsv", sep="\t", index=False, float_format="%.4g")
    summ = R.groupby(["contrast", "method"])[["excess_raw", "excess_adj", "ess_comp", "treated_territory_kept"]].agg(
        ["mean", "min", "max"])
    print(summ.round(3).to_string())


if __name__ == "__main__":
    main()
