# research/reviews/opus_audit/rederive_offsets_background/code/background.py
"""Blind re-derivation, part (b): domain signal per background read, adult H2AK119ub.

Shares: s_c = unique MAPQ>=30 fragments with midpoint in class c / readable total.
Territory: t_c = readable 50 bp bins of class c / readable bins.
D = me3_only (control H3K27me3-only domains); U = unmarked = quiet_genic + quiet_inter.

Pure-background model: all reads in U are background spread uniformly over
territory, so the library background fraction is b = s_U / t_U.
  X (task wording)   = (s_D - s_U * t_D / t_U) / s_U        domain signal per unmarked read
  Y (per background) = (s_D - b t_D) / b = s_D / b - t_D  = t_U * X
The genotype change log2(mut/ctrl) is the same for X and Y.

General model: b free in (0, b_max], b_max = s_U/t_U (signal in U >= 0; U is the
most depleted class). Exact change in domain signal per background read:
  E(b_c, b_m) = log2[(s_D,m/b_m - t_D) / (s_D,c/b_c - t_D)]
First-order form: A(b_c, b_m) = log2(s_D,m/s_D,c) + log2(b_c/b_m).
Reports E - A on a grid.
"""
import argparse
import glob
import sys
import time

import numpy as np
import pandas as pd


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


CL7 = ["me3_only", "bivalent", "active", "ub_other", "flank", "quiet_genic", "quiet_inter"]


def metrics(cnt, terr):
    s_D = cnt["me3_only"] / cnt["readable_total"]
    s_U = (cnt["quiet_genic"] + cnt["quiet_inter"]) / cnt["readable_total"]
    t_D, t_U = terr["me3_only"], terr["unmarked"]
    X = (s_D - s_U * t_D / t_U) / s_U
    b = s_U / t_U
    Y = s_D / b - t_D
    return s_D, s_U, X, Y, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    cnt = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{a.outdir}/shards/counts_*.tsv"))])
    if (cnt[CL7].sum(axis=1) != cnt.readable_total).any():
        raise ValueError("class counts do not sum to readable total")
    terr = pd.read_csv(f"{a.outdir}/territory_ubctrl.tsv", sep="\t").set_index("chrom").loc["autosomes"]
    tr = {c: terr[c] / terr["readable_bins"] for c in CL7}
    tr["unmarked"] = tr["quiet_genic"] + tr["quiet_inter"]
    log(f"territory t_D={tr['me3_only']:.6f} t_U={tr['unmarked']:.6f}")

    ub = cnt[cnt.name.str.startswith("H2AK119ubLate")].copy()
    if len(ub) != 12:
        raise ValueError("expected 12 adult H2AK119ub libraries")
    ub["cond"] = np.where(ub.name.str.contains("Ctrl"), "ctrl", "mut")
    ub["num"] = ub.name.str.extract(r"(\d+)$")[0].astype(int)
    s_D, s_U, X, Y, b = metrics(ub, tr)
    ub["s_D"], ub["s_U"], ub["X"], ub["Y"], ub["b_pure"] = s_D, s_U, X, Y, b
    ub.drop(columns=["path"]).to_csv(f"{a.outdir}/background_libraries.tsv", sep="\t", index=False)
    log("libraries:\n" + ub[["name", "date", "cond", "n_unique", "readable_total", "s_D", "s_U", "X", "Y", "b_pure"]].to_string())

    rows = []
    # (1) pooled counts per genotype
    for cond, g in ub.groupby("cond"):
        tot = g[["me3_only", "quiet_genic", "quiet_inter", "readable_total"]].sum()
        sD, sU, x, y, bb = metrics(tot, tr)
        rows.append(dict(pooling="summed_counts", cond=cond, s_D=sD, s_U=sU, X=x, Y=y, b=bb))
        # (2) arithmetic mean of library shares
        sD, sU = g.s_D.mean(), g.s_U.mean()
        x = (sD - sU * tr["me3_only"] / tr["unmarked"]) / sU
        rows.append(dict(pooling="mean_shares", cond=cond, s_D=sD, s_U=sU, X=x, Y=x * tr["unmarked"], b=sU / tr["unmarked"]))
        # (3) mean of library X
        rows.append(dict(pooling="mean_library_metric", cond=cond, s_D=np.nan, s_U=np.nan, X=g.X.mean(), Y=g.Y.mean(), b=g.b_pure.mean()))
        # (4) geometric mean of shares within date, then mean over dates
        gd = g.groupby("date")[["s_D", "s_U"]].apply(lambda d: np.exp(np.log(d).mean()))
        sD, sU = gd.s_D.mean(), gd.s_U.mean()
        x = (sD - sU * tr["me3_only"] / tr["unmarked"]) / sU
        rows.append(dict(pooling="date_geomean_shares_then_mean", cond=cond, s_D=sD, s_U=sU, X=x, Y=x * tr["unmarked"], b=sU / tr["unmarked"]))
    pooled = pd.DataFrame(rows)
    piv = pooled.pivot(index="pooling", columns="cond", values=["X", "Y"])
    piv[("log2", "mut_over_ctrl")] = np.log2(piv[("Y", "mut")] / piv[("Y", "ctrl")])
    pooled.to_csv(f"{a.outdir}/background_pooled.tsv", sep="\t", index=False)
    log("pooled:\n" + pooled.to_string() + "\n" + piv.to_string())

    # per date (geometric mean of library metric) and per numbered pair
    unit_rows = []
    for date, g in ub.groupby("date"):
        c, m = g[g.cond == "ctrl"], g[g.cond == "mut"]
        unit_rows.append(dict(unit=f"date {date}", n_ctrl=len(c), n_mut=len(m),
                              Y_ctrl=np.exp(np.log(c.Y).mean()), Y_mut=np.exp(np.log(m.Y).mean()),
                              log2_change=np.log2(m.Y).mean() - np.log2(c.Y).mean(),
                              dlog2_sD=np.log2(m.s_D).mean() - np.log2(c.s_D).mean(),
                              dlog2_sU=np.log2(m.s_U).mean() - np.log2(c.s_U).mean()))
    for k in sorted(ub.num.unique()):
        c = ub[(ub.num == k) & (ub.cond == "ctrl")].iloc[0]; m = ub[(ub.num == k) & (ub.cond == "mut")].iloc[0]
        if c.date != m.date:
            raise ValueError(f"pair {k} spans dates")
        unit_rows.append(dict(unit=f"pair {k} ({c.date})", n_ctrl=1, n_mut=1, Y_ctrl=c.Y, Y_mut=m.Y,
                              log2_change=np.log2(m.Y / c.Y), dlog2_sD=np.log2(m.s_D / c.s_D),
                              dlog2_sU=np.log2(m.s_U / c.s_U)))
    units = pd.DataFrame(unit_rows)
    dates = units[units.unit.str.startswith("date")]
    pairs = units[units.unit.str.startswith("pair")]
    units = pd.concat([units, pd.DataFrame([
        dict(unit="mean of 4 dates", log2_change=dates.log2_change.mean(), dlog2_sD=dates.dlog2_sD.mean(), dlog2_sU=dates.dlog2_sU.mean()),
        dict(unit="mean of 6 pairs", log2_change=pairs.log2_change.mean(), dlog2_sD=pairs.dlog2_sD.mean(), dlog2_sU=pairs.dlog2_sU.mean())])])
    units["approx_dsD_minus_dsU"] = units.dlog2_sD - units.dlog2_sU
    units.to_csv(f"{a.outdir}/background_units.tsv", sep="\t", index=False)
    log("units:\n" + units.to_string())

    # algebra: exact vs first-order. Error term (exact - first order) is
    #   log2[(1 - b_m t_D / s_D,m) / (1 - b_c t_D / s_D,c)]
    # i.e. the background share inside the domains. Evaluated for two poolings.
    tD = tr["me3_only"]
    allpts = []
    for pooling in ("mean_shares", "summed_counts"):
        sc = pooled[(pooled.pooling == pooling)].set_index("cond")
        sDc, sDm = sc.loc["ctrl", "s_D"], sc.loc["mut", "s_D"]
        bmc, bmm = sc.loc["ctrl", "b"], sc.loc["mut", "b"]
        def at(bc, bm):
            E = np.log2((sDm / bm - tD) / (sDc / bc - tD)); A = np.log2(sDm / sDc) + np.log2(bc / bm)
            return E, A
        grid = []
        for bc in np.linspace(0.1, bmc, 50):
            for bm in np.linspace(0.1, bmm, 50):
                E, A = at(bc, bm)
                grid.append(dict(pooling=pooling, b_ctrl=bc, b_mut=bm, exact=E, first_order=A, error=E - A,
                                 ratio_term=np.log2(bc / bm)))
        G = pd.DataFrame(grid)
        G.to_csv(f"{a.outdir}/background_algebra_grid_{pooling}.tsv.gz", sep="\t", index=False)
        for lab, bc, bm in [("pure background (b = s_U/t_U)", bmc, bmm),
                            ("equal b at ctrl bound", bmc, bmc), ("equal b = 0.6", 0.6, 0.6),
                            ("equal b = 0.4", 0.4, 0.4), ("equal b = 0.2", 0.2, 0.2), ("equal b = 0.05", 0.05, 0.05),
                            ("b_ctrl = 0.6, b_mut = 0.4", 0.6, 0.4), ("b_ctrl = 0.4, b_mut = 0.6", 0.4, 0.6)]:
            E, A = at(bc, bm)
            allpts.append(dict(pooling=pooling, point=lab, b_ctrl=bc, b_mut=bm, ratio_term=np.log2(bc / bm),
                               dlog2_sD=np.log2(sDm / sDc), exact=E, first_order=A, error=E - A,
                               bg_frac_in_domain_ctrl=bc * tD / sDc, bg_frac_in_domain_mut=bm * tD / sDm))
        near0 = G[G.ratio_term.abs() <= 0.05]
        log(f"[{pooling}] dlog2 s_D = {np.log2(sDm/sDc):.4f}; b bounds ctrl {bmc:.4f} mut {bmm:.4f}; "
            f"grid b in [0.1, bound]: max |exact - first order| = {G.error.abs().max():.4f}; "
            f"exact at |log2(b_c/b_m)| <= 0.05 ranges {near0.exact.min():.4f} to {near0.exact.max():.4f}; "
            f"overall exact range {G.exact.min():.3f} to {G.exact.max():.3f}")
    P = pd.DataFrame(allpts)
    P.to_csv(f"{a.outdir}/background_algebra_points.tsv", sep="\t", index=False)
    log("algebra points:\n" + P.round(4).to_string())


if __name__ == "__main__":
    sys.exit(main())
