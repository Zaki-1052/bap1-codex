# research/reviews/opus_audit/igg_new/code/mb_analysis.py
"""Task part 2 (megabase): IgG background shape at 1 Mb in unmarked (quiet) chromatin, its relation to the
control H2AK119ub megabase density and to the mutant/control H2AK119ub map, and an IgG-shaped version of
O3's 'genotype difference in background fraction' check and O4's megabase bound on b.

Background-fraction-change model. If a library's share in megabase k is s_k = b g_k + (1 - b) sigma_k, with g the
background shape and sigma the signal shape (both shares of readable signal), and only b differs by genotype,
the mutant/control map is a monotone function of r_k = g_k / s_ctrl,k alone:
  map_k = log2[ A (1 - b_c r_k) + b_m r_k ] + const,  A = (1 - b_m)/(1 - b_c).
So a spline of map on log r_k bounds what any such model can explain. O3 used a territory-shaped background
(r_k = 1 / density_k). Here g is the measured IgG shape.

Inputs: results/mb_table.tsv.gz (this unit), investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz
(fragment counts per Mb in the same quiet mask: classes 0-1 minus Cre artifact and lab blacklist bins),
investigations/ub_composition/results/library_shares.tsv (readable totals per library).
Outputs: results/mb_shapes.tsv.gz, results/mb_correlations.tsv, results/mb_bchange_models.tsv,
results/mb_bchange_fit.tsv, results/mb_b_bound.tsv.
"""
import datetime
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

OUT = Path(__file__).resolve().parents[1] / "results"
UB = Path("/data2/codex/research/investigations/ub_composition")


def spline_fit(x, y, k=8):
    """Same truncated-cubic basis as investigations/ub_composition/code/map_density_residual.py."""
    knots = np.quantile(x, np.linspace(0, 1, k + 1)[1:-1])
    B = np.column_stack([np.ones_like(x), x] + [np.clip(x - t, 0, None) ** 3 for t in knots])
    beta, *_ = np.linalg.lstsq(B, y, rcond=None)
    return B @ beta


def spline2_fit(x1, x2, y, k=8):
    """Additive two-variable version."""
    def basis(x):
        kn = np.quantile(x, np.linspace(0, 1, k + 1)[1:-1])
        return [x] + [np.clip(x - t, 0, None) ** 3 for t in kn]
    B = np.column_stack([np.ones_like(x1)] + basis(x1) + basis(x2))
    beta, *_ = np.linalg.lstsq(B, y, rcond=None)
    return B @ beta


def r2(y, p):
    return 1 - np.var(y - p) / np.var(y)


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
    T = pd.read_csv(OUT / "mb_table.tsv.gz", sep="\t")
    M = pd.read_csv(UB / "specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
    ub = M[(M.mark == "H2AK119ubLate")]
    L = pd.read_csv(UB / "results/library_shares.tsv", sep="\t", dtype={"date": str})
    L = L[(L.mark == "H2AK119ubLate") & (L.genotype == "ctrl")]
    rtot = L.groupby("date").readable_total.sum()
    dates = sorted(ub.date.unique())
    print("dates", dates, "ctrl readable totals", rtot.to_dict())
    W = ub.pivot_table(index=["chrom", "mb"], columns="date", values="lr")
    Cc = ub.pivot_table(index=["chrom", "mb"], columns="date", values="c")
    T = T.set_index(["chrom", "mb"])
    # quiet-bp agreement between this unit's mask and the regional-map mask
    qb = ub.groupby(["chrom", "mb"]).quiet_bp.first()
    j = pd.concat([T.quiet_bp, qb.rename("qb_map")], axis=1).dropna()
    print("quiet bp mask agreement: max |diff|", int((j.quiet_bp - j.qb_map).abs().max()), "over", len(j), "Mb")
    keep = T.index[(T.quiet_bp >= 200_000)]
    keep = keep.intersection(W.dropna().index)
    T, W, Cc = T.loc[keep], W.loc[keep], Cc.loc[keep]
    print("megabases kept (quiet_bp >= 200 kb, all dates present):", len(keep))
    # shapes: share of the track's readable signal in the quiet part of Mb k, per quiet bp (so 1 = territory-average)
    rd = {n: T[f"r_{n}"].sum() for n in ["IgGnegCtrl1", "IgGnegCtrl2"]}
    tot_r = pd.read_csv(OUT / "class_shares.tsv", sep="\t")
    tot_r = tot_r[(tot_r.variant == "all_readable") & (tot_r.cls != "quiet")].groupby("track").signal.sum()
    qbp_share = T.quiet_bp / T.quiet_bp.sum()
    S = pd.DataFrame(index=T.index)
    for n in ["IgGnegCtrl1", "IgGnegCtrl2"] + [f"H2AK119ubCtrl{i}" for i in range(1, 7)] + [f"H2AK119ubMut{i}" for i in range(1, 7)]:
        S[n] = (T[f"q_{n}"] / tot_r[n]) / qbp_share   # quiet share per unit quiet territory, genome-readable denominator
    S["IgG_mean"] = S[["IgGnegCtrl1", "IgGnegCtrl2"]].mean(axis=1)
    S["ub_cov_ctrl"] = S[[f"H2AK119ubCtrl{i}" for i in range(1, 7)]].mean(axis=1)
    S["ub_cov_mut"] = S[[f"H2AK119ubMut{i}" for i in range(1, 7)]].mean(axis=1)
    for d in dates:
        S[f"ub_frag_ctrl_{d}"] = (Cc[d] / rtot[d]) / qbp_share
    S["ub_frag_ctrl"] = S[[f"ub_frag_ctrl_{d}" for d in dates]].mean(axis=1)
    S["ub_map"] = W.mean(axis=1)
    S["IgG2_over_IgG1_log2"] = np.log2(S.IgGnegCtrl2 / S.IgGnegCtrl1)
    S["IgG2_over_IgG1_log2"] -= S["IgG2_over_IgG1_log2"].median()
    S["mean_rf"] = T.mean_rf
    S["log2_r_igg"] = np.log2(S.IgG_mean / S.ub_frag_ctrl)       # background relative to control ub, IgG shape
    S["log2_r_terr"] = np.log2(1 / S.ub_frag_ctrl)               # same with a territory-shaped background (O3)
    S.to_csv(OUT / "mb_shapes.tsv.gz", sep="\t")
    pairs = [("IgGnegCtrl1", "IgGnegCtrl2"), ("IgG_mean", "ub_frag_ctrl"), ("IgG_mean", "ub_cov_ctrl"),
             ("IgG_mean", "ub_map"), ("IgG2_over_IgG1_log2", "ub_map"), ("ub_frag_ctrl", "ub_map"),
             ("log2_r_igg", "ub_map"), ("log2_r_terr", "ub_map"), ("IgG_mean", "mean_rf"), ("ub_frag_ctrl", "mean_rf"),
             ("ub_frag_ctrl", "ub_cov_ctrl")]
    rows = []
    for a, b in pairs:
        x, y = S[a].to_numpy(), S[b].to_numpy()
        xl = np.log2(x) if a in ("IgGnegCtrl1", "IgGnegCtrl2", "IgG_mean", "ub_frag_ctrl", "ub_cov_ctrl") else x
        yl = np.log2(y) if b in ("IgGnegCtrl2", "ub_frag_ctrl", "ub_cov_ctrl") else y
        rows.append(dict(a=a, b=b, n=len(x), pearson_log_scale=pearsonr(xl, yl)[0], spearman=spearmanr(x, y)[0]))
    COR = pd.DataFrame(rows)
    COR.to_csv(OUT / "mb_correlations.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print("\nmegabase correlations (quiet chromatin):\n", COR.round(3).to_string(index=False))
    print("\nIgG shape spread (log2, quiet): sd IgG1 %.3f IgG2 %.3f; ub_frag_ctrl sd %.3f" %
          (np.log2(S.IgGnegCtrl1).std(), np.log2(S.IgGnegCtrl2).std(), np.log2(S.ub_frag_ctrl).std()))

    # b-change model check, O3 design: map on dates A, predictors from control counts on the other dates B
    mrows = []
    for a in itertools.combinations(dates, 2):
        b = tuple(d for d in dates if d not in a)
        ya = W[list(a)].mean(axis=1).to_numpy()
        yb = W[list(b)].mean(axis=1).to_numpy()
        dB = np.log2(S[[f"ub_frag_ctrl_{d}" for d in b]].mean(axis=1).to_numpy())
        dA = np.log2(S[[f"ub_frag_ctrl_{d}" for d in a]].mean(axis=1).to_numpy())
        ig = np.log2(S.IgG_mean.to_numpy())
        res = {}
        for label, xa, xb in (("territory_bg: log density", dB, dA),
                              ("IgG_bg: log(IgG/density)", ig - dB, ig - dA)):
            pa, pb = spline_fit(xa, ya), spline_fit(xb, yb)
            res[label] = (r2(ya, pa), r2(yb, pb), pearsonr(ya - pa, yb - pb)[0])
        pa, pb = spline2_fit(dB, ig, ya), spline2_fit(dA, ig, yb)
        res["both: spline(density)+spline(IgG)"] = (r2(ya, pa), r2(yb, pb), pearsonr(ya - pa, yb - pb)[0])
        for label, (ra, rb, rr) in res.items():
            mrows.append(dict(map_dates="+".join(a), predictor=label, R2_on_A=ra, R2_on_B=rb, r_residuals_A_vs_B=rr,
                              r_raw_maps=pearsonr(ya, yb)[0], n=len(ya)))
    MR = pd.DataFrame(mrows)
    MR = MR[MR.map_dates.isin(["+".join(a) for a in itertools.combinations(dates, 2) if dates[0] in a])]
    MR.to_csv(OUT / "mb_bchange_models.tsv", sep="\t", index=False)
    print("\nmap explained by background-fraction-change predictors (disjoint dates):\n", MR.round(3).to_string(index=False))

    # exact two-parameter b-change fit on the date-mean map, IgG shape, fragment control shares
    s_c = S.ub_frag_ctrl * qbp_share   # share of control readable fragments in quiet Mb k
    fits = []
    total_readable_bp = pd.read_csv(OUT / "mb_table.tsv.gz", sep="\t").readable_bp.sum()
    # 'mappable' drops megabases whose control MAPQ>=30 quiet density is < 0.3 of average: there the IgG bigWig
    # (not MAPQ>=30 filtered) keeps signal that the fragment counts lack, and a single such Mb fixes b_ctrl <= 1/max r_k.
    for subset, gname in [(s, g) for s in ("all", "mappable") for g in ("IgG_mean", "territory")]:
        sel = np.ones(len(S), dtype=bool) if subset == "all" else (S.ub_frag_ctrl >= 0.3).to_numpy()
        if gname == "territory":
            g = T.quiet_bp / total_readable_bp        # uniform background: share = territory share of readable genome
        else:
            g = S[gname] * qbp_share                  # IgG share of its readable signal in quiet Mb k
        rk = (g / s_c).to_numpy()[sel]
        y = S.ub_map.to_numpy()[sel]
        bmax = 1 / rk.max()
        best = None
        for bc in np.linspace(0, min(bmax, 0.999), 120):
            for bm in np.linspace(0, 0.999, 200):
                A = (1 - bm) / (1 - bc)
                z = A * (1 - bc * rk) + bm * rk
                if np.any(z <= 0):
                    continue
                p = np.log2(z)
                p = p - p.mean() + y.mean()
                sse = float(((y - p) ** 2).sum())
                if best is None or sse < best[0]:
                    best = (sse, bc, bm)
        sse, bc, bm = best
        fits.append(dict(subset=subset, background=gname, b_ctrl=bc, b_mut=bm, R2=1 - sse / ((y - y.mean()) ** 2).sum(),
                         b_ctrl_max_allowed=bmax, spline_R2_upper=r2(y, spline_fit(np.log2(rk), y)), n=len(y)))
    F = pd.DataFrame(fits)
    F.to_csv(OUT / "mb_bchange_fit.tsv", sep="\t", index=False)
    print("\nexact b-change fit on the date-mean map:\n", F.round(4).to_string(index=False))

    # O4-style megabase bound on b with the IgG shape: all readable signal per Mb, coverage sources
    T2 = pd.read_csv(OUT / "mb_table.tsv.gz", sep="\t")
    T2 = T2[T2.readable_bp >= 300_000]
    brow = []
    for g in ["IgGnegCtrl1", "IgGnegCtrl2"]:
        gk = T2[f"r_{g}"] / tot_r[g]
        for s in [f"H2AK119ubCtrl{i}" for i in range(1, 7)] + ["territory"]:
            sk = (T2.readable_bp / T2.readable_bp.sum()) if s == "territory" else T2[f"r_{s}"] / tot_r[s]
            ratio = sk / gk
            ratio = ratio[np.isfinite(ratio)]
            brow.append(dict(shape=g, source=s, n_mb=len(ratio), q005=ratio.quantile(0.005), q01=ratio.quantile(0.01),
                             q05=ratio.quantile(0.05), median=ratio.median(), minimum=ratio.min()))
        # territory-shaped reference (O4 analogue on the coverage tracks)
    for s in [f"H2AK119ubCtrl{i}" for i in range(1, 7)]:
        sk = T2[f"r_{s}"] / tot_r[s]
        ratio = sk / (T2.readable_bp / T2.readable_bp.sum())
        brow.append(dict(shape="territory", source=s, n_mb=len(ratio), q005=ratio.quantile(0.005), q01=ratio.quantile(0.01),
                         q05=ratio.quantile(0.05), median=ratio.median(), minimum=ratio.min()))
    BB = pd.DataFrame(brow)
    BB.to_csv(OUT / "mb_b_bound.tsv", sep="\t", index=False)
    print("\nmegabase bound on b: quantiles of s_k/g_k over 1 Mb windows with >= 300 kb readable:\n", BB.round(3).to_string(index=False))
    print("UTC done", datetime.datetime.now(datetime.timezone.utc).isoformat())


if __name__ == "__main__":
    main()
