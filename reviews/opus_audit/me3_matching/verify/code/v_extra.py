# research/reviews/opus_audit/me3_matching/verify/code/v_extra.py
"""Extra checks for the me3_matching verification.

1. Element-level excess (M3): whole active elements (maximal runs of active-class bins regardless of
   overlay) with any ub-up bin vs elements with no DiffBind bin, using the verifier's units/counts.
2. H3K27ac-peak-bin restriction (M1 table row): verifier's subclassification on the auditor's segments
   restricted to segments inside control H3K27ac peaks (frac_ac == 1), up vs none and up vs invariant.
3. Split-half reliability of held-out change estimates on the verifier's units (disjoint dates).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v_analysis as V  # noqa: E402
import v_crosscheck as XC  # noqa: E402


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def elements():
    U = V.U
    a = U[U.kind == "active_run"].sort_values(["chrom", "b0"])
    # a new element starts when the run is not adjacent to the previous active run on the same chromosome
    new = (a.chrom.diff() != 0) | (a.b0.to_numpy() != np.r_[-1, a.b1.to_numpy()[:-1]])
    el = np.cumsum(new.to_numpy()) - 1
    a = a.assign(element=el)
    rows = []
    for p in V.PAIRS:
        cl, ml, d = V.pair(p)
        g = pd.DataFrame({"element": a.element.to_numpy(), "up": (a.ovl.to_numpy() == 1), "anycall": a.ovl.to_numpy() > 0,
                          "M": V.CNT[ml][a.unit.to_numpy()], "C": V.CNT[cl][a.unit.to_numpy()]}).groupby("element").agg(
            up=("up", "any"), anycall=("anycall", "any"), M=("M", "sum"), C=("C", "sum"))
        e_up = np.log2((g[g.up].M.sum() / V.TOT[ml]) / (g[g.up].C.sum() / V.TOT[cl]))
        e_no = np.log2((g[~g.anycall].M.sum() / V.TOT[ml]) / (g[~g.anycall].C.sum() / V.TOT[cl]))
        rows.append(dict(check="element_level", pair=p, n_up=int(g.up.sum()), n_none=int((~g.anycall).sum()), value=e_up - e_no))
    return rows


def acpeak():
    S = pd.read_parquet(XC.AUD / "segments.parquet", columns=["n_bins", "lab", "ovl", "acbit"])
    rows = []
    for p in [1, 2, 3, 4]:
        Cv = np.load(XC.AUD / f"counts/H3K27me3LateCtrl{p}.npy").astype(float)
        Mv = np.load(XC.AUD / f"counts/H3K27me3LateMut{p}.npy").astype(float)
        NC, NM = Cv.sum(), Mv.sum()
        Xa = pd.read_parquet(XC.AUD / f"covariates_active_pair{p}.parquet").set_index("seg")
        seg = Xa.index.to_numpy()
        q = S.n_bins.to_numpy()[seg].astype(float)
        ovl, acb = S.ovl.to_numpy()[seg], S.acbit.to_numpy()[seg]
        Mv, Cv = Mv[seg], Cv[seg]
        X = Xa.reset_index(drop=True).rename(columns={"ac_change": "ac_chg", "ac_ctrl": "ac_lvl", "ub_ctrl": "ub_lvl",
                                                      "ub_change": "ub_chg", "log2_width": "width", "me3_ctrl_p12": "me3_p12"})
        up = np.flatnonzero((ovl == 1) & (acb == 1))
        for cname, cc in [("none", 0), ("invariant", 3)]:
            c_idx = np.flatnonzero((ovl == cc) & (acb == 1))
            for sname, spec in [("ac_chg5", [("ac_chg", 5)]),
                                ("full5x3x3x3x3", [("ac_chg", 5), ("ac_lvl", 3), ("ub_lvl", 3), ("width", 3), ("me3_p12", 3)])]:
                wc, keep = XC.strat_weights(X, q, up, c_idx, spec)
                wterr = wc * q[c_idx]
                rows.append(dict(check=f"acpeak_up_vs_{cname}_{sname}", pair=p,
                                 raw=XC.er(Mv, Cv, NM, NC, up) - XC.er(Mv, Cv, NM, NC, c_idx),
                                 value=XC.er(Mv, Cv, NM, NC, up[keep]) - XC.er(Mv, Cv, NM, NC, c_idx, wc),
                                 kept=q[up][keep].sum() / q[up].sum(), ess=wterr.sum() ** 2 / np.sum(wterr ** 2)))
    return rows


def reliability():
    a = np.flatnonzero(V.ACT)
    q = V.Q[a]
    L = V.LIB
    rows = []
    for assay, d1, d2 in [("H2AK119ub", ["2023-09-27", "2024-01-03"], ["2024-07-25", "2025-05-14"]),
                          ("H3K27ac", ["2024-01-03", "2025-04-01"], ["2024-08-12"])]:
        def ch(ds):
            s = L[(L.assay == assay) & (L.stage == "adult") & (L.date.isin(ds))]
            return V.chg(list(s[s.genotype == "mut"].library), list(s[s.genotype == "ctrl"].library))[a]
        c1, c2 = ch(d1), ch(d2)
        for wn, w in [("unweighted", np.ones(a.size)), ("territory", q)]:
            m1, m2 = np.average(c1, weights=w), np.average(c2, weights=w)
            r = np.sum(w * (c1 - m1) * (c2 - m2)) / np.sqrt(np.sum(w * (c1 - m1) ** 2) * np.sum(w * (c2 - m2) ** 2))
            rows.append(dict(check=f"reliability_{assay}_{wn}", pair=0, value=r))
    return rows


def main():
    R = pd.DataFrame(elements() + acpeak() + reliability())
    R.to_csv(V.RES / "v_extra.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    log("\n" + R.round(4).to_string())
    a = R[R.check.str.startswith("acpeak")]
    log("\n" + a.groupby("check")[["raw", "value", "kept", "ess"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
