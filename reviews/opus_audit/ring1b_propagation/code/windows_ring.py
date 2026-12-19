# research/reviews/opus_audit/ring1b_propagation/code/windows_ring.py
"""Task 3 (KR windows). Astra's 'higher H3K4me3 and RING1B' group (acquisition/reach.py mark_increase,
regulatory_dna/match.py; FINDINGS.md table 'Higher H3K4me3 and RING1B') requires, at a 500 bp window,
pooled unique fragments >= 10 in the central 1 kb and log2((mean mutant CPM + .25)/(mean control CPM + .25))
> 0.5, with RING1B computed over Ring1Bctrl1-3 vs Ring1Bmut1-3 (lab prep 260810 pairs p1-p3). Two of those
three mutants (Ring1Bmut1 = 260810_index_2, Ring1Bmut2 = index_4) show no Bap1 floxed-core deficit
(settle_ctrl3). This script recomputes the RING1B criterion per pair and for the deleted pairs only
(p3 = Ring1Bctrl3/mut3; p4 = Ring1Bctrl4/mut4, prep 260430), reports set overlap, and the unweighted DNA
effect (total_adult, adult mutant minus control total modified CG, per screen) in each arm.

It does NOT rerun Astra's calibrated matching (13.22-point estimate); it reports unmatched arm means and the
membership changes the matching would inherit.

Inputs: acquisition/results/windows.parquet (131,550 windows; flags, ring_d, ring_pool, total_adult{screen});
work/retained/acquisition/reads/Ring1B*_lab.parquet (250 bp midpoint bins; 'unique' = MAPQ>=30 both mates,
duplicates collapsed by outer coordinates); acquisition/results/counts_base.tsv (library 'unique' totals).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ACQ = Path("/data2/codex/research/investigations/acquisition/results")
READS = Path("/data2/codex/work/retained/acquisition/reads")
OUT = Path(__file__).resolve().parents[1] / "results"
AUTO = [f"chr{i}" for i in range(1, 20)]
STEP = 250
LIBS = ["Ring1Bctrl1", "Ring1Bmut1", "Ring1Bctrl2", "Ring1Bmut2", "Ring1Bctrl3", "Ring1Bmut3", "Ring1Bctrl4", "Ring1Bmut4"]
PAIRS = {"p1": ("Ring1Bctrl1", "Ring1Bmut1"), "p2": ("Ring1Bctrl2", "Ring1Bmut2"),
         "p3": ("Ring1Bctrl3", "Ring1Bmut3"), "p4": ("Ring1Bctrl4", "Ring1Bmut4")}
SCREENS = ["11", "12", "21", "22"]


def near_counts(w):
    out = {lib: np.zeros(len(w), dtype=np.int64) for lib in LIBS}
    for ix, c in enumerate(AUTO):
        sel = np.flatnonzero(w.chrom.to_numpy() == c)
        if not len(sel):
            continue
        idx = w.start.to_numpy()[sel] // STEP
        assert np.all(w.start.to_numpy()[sel] % STEP == 0)
        for lib in LIBS:
            v = pq.ParquetFile(READS / f"{lib}_lab.parquet").read_row_group(ix, columns=["unique"]).column(0).to_numpy()
            p = np.concatenate([[0], np.cumsum(v, dtype=np.int64)])
            out[lib][sel] = p[idx + 3] - p[idx - 1]  # bins idx-1 .. idx+2 = [start-250, start+750)
    return pd.DataFrame(out)


def contrast(cnt, size, ctrls, muts):
    c = (cnt[ctrls] * (1e6 / size[ctrls])).mean(axis=1)
    m = (cnt[muts] * (1e6 / size[muts])).mean(axis=1)
    return np.log2((m + .25) / (c + .25)), cnt[ctrls + muts].sum(axis=1)


def main():
    w = pd.read_parquet(ACQ / "windows.parquet")
    meta = pd.read_csv(ACQ / "counts_base.tsv", sep="\t")
    size = meta.set_index("sample").loc[LIBS, "unique"].astype(float)
    cnt = near_counts(w)
    cnt.insert(0, "start", w.start.values); cnt.insert(0, "chrom", w.chrom.values)
    cnt.to_parquet(OUT / "kr_window_ring_counts.parquet", index=False)
    d6, pool6 = contrast(cnt, size, ["Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3"], ["Ring1Bmut1", "Ring1Bmut2", "Ring1Bmut3"])
    dx, _ = contrast(cnt, size, ["Ring1Bctrl4"], ["Ring1Bmut4"])
    # validation against the archived window table
    print("max |ring_d recomputed - archived|", float(np.abs(d6 - w.ring_d).max()),
          " pool equal:", bool(np.array_equal(pool6.to_numpy(), w.ring_pool.to_numpy())),
          " ring_extra_d max diff", float(np.abs(dx - w.ring_extra_d).max()))
    orig = (pool6 >= 10) & (d6 > .5)
    assert np.array_equal(orig.to_numpy(), w.flag_ring.to_numpy()), "cannot reproduce flag_ring"
    defs = {"orig_p1p2p3": orig}
    dd, pd4 = contrast(cnt, size, ["Ring1Bctrl3", "Ring1Bctrl4"], ["Ring1Bmut3", "Ring1Bmut4"])
    du, pu4 = contrast(cnt, size, ["Ring1Bctrl1", "Ring1Bctrl2"], ["Ring1Bmut1", "Ring1Bmut2"])
    defs["deleted_p3p4"] = (pd4 >= 10) & (dd > .5)
    defs["undeleted_p1p2"] = (pu4 >= 10) & (du > .5)
    per = {}
    for p, (c, m) in PAIRS.items():
        per[p], _ = contrast(cnt, size, [c], [m])
    defs["deleted_both_pairs_pos"] = (pd4 >= 10) & (per["p3"] > .5) & (per["p4"] > 0)
    # rank-matched: same number of windows as the original criterion, top by deleted-pairs d among pool>=10
    n0 = int(orig.sum())
    elig = (pd4 >= 10)
    thr = np.sort(dd[elig].to_numpy())[::-1][n0 - 1]
    defs["deleted_p3p4_rankmatched"] = elig & (dd >= thr)
    thr_u = np.sort(du[(pu4 >= 10)].to_numpy())[::-1][n0 - 1]
    defs["undeleted_p1p2_rankmatched"] = (pu4 >= 10) & (du >= thr_u)
    defs["none_k4_only"] = pd.Series(True, index=w.index)  # KR defined by H3K4me3 alone
    print("rank-matched thresholds: deleted d >=", round(float(thr), 3), " undeleted d >=", round(float(thr_u), 3))
    D = pd.DataFrame({"chrom": w.chrom, "start": w.start, "d_orig": d6, "pool_orig": pool6, "d_del": dd, "pool_del": pd4,
                      "d_undel": du, "pool_undel": pu4, **{f"d_{p}": v for p, v in per.items()}})
    D.to_parquet(OUT / "kr_window_ring_d.parquet", index=False)
    print("correlation of per-pair d over windows with pool6>=10:")
    print(D.loc[pool6 >= 10, [f"d_{p}" for p in PAIRS]].corr().round(3).to_string())
    rows = []
    for s in SCREENS:
        gain = w[f"gain{s}"].to_numpy()
        y = w[f"total_adult{s}"].to_numpy()
        k4 = w.flag_k4.to_numpy(); acl = w.flag_ac_loss.to_numpy()
        kr0 = gain & k4 & orig.to_numpy() & ~acl
        for name, r in defs.items():
            r = r.to_numpy()
            kr = gain & k4 & r & ~acl
            ac = gain & acl & ~(k4 & r)
            rows.append({"screen": s, "definition": name, "n_gain": int(gain.sum()),
                         "n_KR": int(kr.sum()), "n_Ac": int(ac.sum()),
                         "KR_retained_from_orig": int((kr & kr0).sum()), "KR_dropped_from_orig": int((kr0 & ~kr).sum()),
                         "KR_added": int((kr & ~kr0).sum()),
                         "jaccard_vs_orig": (kr & kr0).sum() / max((kr | kr0).sum(), 1),
                         "mean_T_KR": np.nanmean(y[kr]), "mean_T_Ac": np.nanmean(y[ac]),
                         "KR_minus_Ac": np.nanmean(y[kr]) - np.nanmean(y[ac]),
                         "mean_T_KR_retained": np.nanmean(y[kr & kr0]) if (kr & kr0).any() else np.nan,
                         "mean_T_KR_dropped": np.nanmean(y[kr0 & ~kr]) if (kr0 & ~kr).any() else np.nan,
                         "mean_T_KR_added": np.nanmean(y[kr & ~kr0]) if (kr & ~kr0).any() else np.nan,
                         "frac_KR_below_minus5": np.mean(y[kr] < -5)})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "kr_membership_effects.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 260)
    print(R.round(3).to_string(index=False))
    A = R.groupby("definition")[["n_KR", "n_Ac", "KR_retained_from_orig", "KR_dropped_from_orig", "KR_added",
                                 "jaccard_vs_orig", "mean_T_KR", "mean_T_Ac", "KR_minus_Ac", "mean_T_KR_retained",
                                 "mean_T_KR_dropped", "mean_T_KR_added"]].mean()
    A.to_csv(OUT / "kr_membership_effects_screen_mean.tsv", sep="\t", float_format="%.4f")
    print(A.round(3).to_string())
    # first-split counts as in FINDINGS ('2,070/3,259 with higher H3K4me3 and RING1B have over five points less')
    s = "11"
    gain = w[f"gain{s}"].to_numpy(); y = w[f"total_adult{s}"].to_numpy()
    for name in ["orig_p1p2p3", "deleted_p3p4", "deleted_p3p4_rankmatched", "undeleted_p1p2"]:
        sel = gain & w.flag_k4.to_numpy() & defs[name].to_numpy()
        print(f"screen 11 gain & k4 & ring[{name}]: {int((y[sel] < -5).sum())}/{int(sel.sum())} below -5 points")


if __name__ == "__main__":
    main()
