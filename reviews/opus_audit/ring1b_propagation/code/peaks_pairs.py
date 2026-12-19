# research/reviews/opus_audit/ring1b_propagation/code/peaks_pairs.py
"""Task 2 (per-peak, per-pair support) and task 3 (Astra summit sets that use the lab RING1B call).

Inputs
  results/diffbind/counts8_raw_on_3rep_consensus.tsv  raw DiffBind read counts of all eight RING1B libraries on
      the 17,175 consensus peaks of the lab's 260929_adult_Ring1B_3rep run (diffbind_recall.R, attempt 2)
  results/diffbind/counts8_libsizes.tsv                DiffBind full-library sizes
  results/diffbind/deseq2_refits.tsv.gz                DESeq2 refits (designs listed in refits.R)
  lab 3rep results_ap.txt                              the call Astra used (FDR < .05; Fold sign)
  ring_dna/results/anchors.tsv.gz, peak_estimates.tsv.gz, group_summits.tsv.gz  (Astra; per-summit DNA effects)
  valleys: work/retained/ring_dna/properties.parquet (held-out DNA per split) and valleys/results/fate_assignments.parquet
  Cre artifact BED (mariner_hi-c/tads/cre_artifact_blacklist.bed)

Per-pair effect at a peak: LFC_p = log2((m+.5)/L_m) - log2((c+.5)/L_c), L = DiffBind full-library reads.
Centered LFC: subtract, within each pair, the median LFC_p of non-differential peaks (FDR >= .05) in the same
control-concentration decile (removes a pair-specific signal-fraction shift that grows with peak strength).
'Deleted support' of a call: centered LFC in the call's direction in BOTH p3 and p4; 'undeleted support':
in both p1 and p2. A stricter version requires |centered LFC| > 0.5 in both.
"""
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parents[1]
RES = H / "results"
DB = RES / "diffbind"
LAB = Path("/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt")
RD = Path("/data2/codex/research/investigations/ring_dna/results")
VAL = Path("/data2/codex/research/investigations/valleys/results")
PROP = Path("/data2/codex/work/retained/ring_dna/properties.parquet")
CRE = Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
PAIRS = {"p1": ("ctrl1", "mut1"), "p2": ("ctrl2", "mut2"), "p3": ("ctrl3", "mut3"), "p4": ("ctrl4", "mut4")}


def peak_table():
    lab = pd.read_csv(LAB, sep="\t")
    lab["source_row"] = np.arange(1, len(lab) + 1)
    lab["key"] = lab.Peak_Chr + " " + lab.Peak_Start.astype(str) + " " + lab.Peak_End.astype(str)
    cnt = pd.read_csv(DB / "counts8_raw_on_3rep_consensus.tsv", sep="\t")
    # R's paste() wrote one coordinate in scientific notation (104000000 -> 1.04e+08); normalize keys
    normkey = lambda k: " ".join([k.split()[0]] + [str(int(float(v))) for v in k.split()[1:]])
    cnt["key"] = cnt.key.map(normkey)
    ls = pd.read_csv(DB / "counts8_libsizes.tsv", sep="\t").set_index("ID").Reads.astype(float)
    assert cnt.key.is_unique and set(cnt.key) == set(lab.key), "count keys differ from lab peaks"
    t = lab.merge(cnt, on="key", validate="1:1")
    t["call"] = np.where(t.FDR < .05, np.where(t.Fold > 0, "gain", "loss"), "other")
    t["conc_decile"] = pd.qcut(t.Conc_ctrl, 10, labels=False)
    for p, (c, m) in PAIRS.items():
        t[f"lfc_{p}"] = np.log2((t[m] + .5) / ls[m]) - np.log2((t[c] + .5) / ls[c])
        med = t[t.call == "other"].groupby("conc_decile")[f"lfc_{p}"].median()
        t[f"clfc_{p}"] = t[f"lfc_{p}"] - t.conc_decile.map(med)
    # Cre artifact windows
    cre = pd.read_csv(CRE, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    t["in_cre"] = False
    for r in cre.itertuples():
        t.loc[(t.Peak_Chr == r.chrom) & (t.Peak_End > r.start) & (t.Peak_Start - 1 < r.end), "in_cre"] = True
    # refits
    if not (DB / "deseq2_refits.tsv.gz").exists():
        print("WARNING: refit table absent; refit columns omitted in this run")
        R = pd.DataFrame(columns=["design", "norm", "counts", "key", "padj", "log2FC"])
    else:
        R = pd.read_csv(DB / "deseq2_refits.tsv.gz", sep="\t")
    for (des, norm, cts), g in R.groupby(["design", "norm", "counts"]):
        g = g.assign(key=g.key.map(normkey)).set_index("key")
        t[f"padj_{des}_{norm}_{cts}"] = t.key.map(g.padj)
        t[f"l2fc_{des}_{norm}_{cts}"] = t.key.map(g.log2FC)
    sgn = np.where(t.call == "gain", 1, np.where(t.call == "loss", -1, 0))
    for lab_, ps in [("del", ["p3", "p4"]), ("undel", ["p1", "p2"])]:
        t[f"{lab_}_support"] = np.all([sgn * t[f"clfc_{p}"] > 0 for p in ps], axis=0) & (sgn != 0)
        t[f"{lab_}_support_strict"] = np.all([sgn * t[f"clfc_{p}"] > .5 for p in ps], axis=0) & (sgn != 0)
    t["p3_support"] = (sgn * t.clfc_p3 > 0) & (sgn != 0)
    return t


def summarize_calls(t):
    rows = []
    for call in ["gain", "loss"]:
        s = t[t.call == call]
        for sub, ss in [("all", s), ("outside_cre", s[~s.in_cre])]:
            r = {"call": call, "subset": sub, "n": len(ss), "n_in_cre": int(ss.in_cre.sum())}
            sg = 1 if call == "gain" else -1
            for p in PAIRS:
                r[f"mean_clfc_{p}"] = ss[f"clfc_{p}"].mean()
                r[f"frac_dir_{p}"] = (sg * ss[f"clfc_{p}"] > 0).mean()
            for k in ["del_support", "del_support_strict", "undel_support", "undel_support_strict", "p3_support"]:
                r[k] = int(ss[k].sum())
            for des in [f"{d}_{n}_{c}" for d in ["3rep_labelled", "deleted_p3p4_paired", "undeleted_p1p2_paired",
                                                  "all8_group_del_vs_ctrl", "all8_group_undel_vs_ctrl", "all8_labelled_prep"]
                        for n in ["lib", "rle"] for c in ["frag", "x2"]]:
                col = f"padj_{des}"
                if col in ss:
                    r[f"sig_same_dir_{des}"] = int(((ss[col] < .05) & (sg * ss[f"l2fc_{des}"] > 0)).sum())
            rows.append(r)
    # non-differential peaks as reference
    o = t[t.call == "other"]
    r = {"call": "other", "subset": "all", "n": len(o), "n_in_cre": int(o.in_cre.sum())}
    for p in PAIRS:
        r[f"mean_clfc_{p}"] = o[f"clfc_{p}"].mean()
    rows.append(r)
    return pd.DataFrame(rows)


def refit_counts(t):
    rows = []
    for c in [c for c in t.columns if c.startswith("padj_")]:
        des = c[5:]
        l = t[f"l2fc_{des}"]
        up = (t[c] < .05) & (l > 0)
        dn = (t[c] < .05) & (l < 0)
        rows.append({"design": des, "up": int(up.sum()), "down": int(dn.sum()),
                     "up_overlap_lab_gain": int((up & (t.call == "gain")).sum()),
                     "down_overlap_lab_loss": int((dn & (t.call == "loss")).sum()),
                     "up_in_cre": int((up & t.in_cre).sum())})
    return pd.DataFrame(rows)


def ring_dna_sets(t):
    """Reclassify the RING1B label of H2AK119ub-gain summits (panel ub) and RING1B summits (panel ring)."""
    a = pd.read_csv(RD / "anchors.tsv.gz", sep="\t")
    e = pd.read_csv(RD / "peak_estimates.tsv.gz", sep="\t")
    g = pd.read_csv(RD / "group_summits.tsv.gz", sep="\t")
    x = e.merge(a[["panel", "row", "ring_source_row"]], on=["panel", "row"], validate="1:1")
    x = x.merge(g[["panel", "row", "ctrl_ac", "group"]], on=["panel", "row"], how="left")
    tt = t.set_index("source_row")
    for col in ["del_support", "del_support_strict", "undel_support", "p3_support", "in_cre",
                "clfc_p1", "clfc_p2", "clfc_p3", "clfc_p4"]:
        x[col] = x.ring_source_row.map(tt[col])
    x.to_csv(RES / "ring_dna_summits_with_pair_support.tsv.gz", sep="\t", index=False, float_format="%.5g")
    out = []
    ub = x[(x.panel == "ub") & (x.direction == "gain")]
    base = ub[ub.ring_direction == "other"].total_adult.mean()
    for lab_, sel in [("all_484", ub.ring_direction.eq("gain")),
                      ("del_support", ub.ring_direction.eq("gain") & ub.del_support.eq(True)),
                      ("not_del_support", ub.ring_direction.eq("gain") & ub.del_support.eq(False)),
                      ("del_support_strict", ub.ring_direction.eq("gain") & ub.del_support_strict.eq(True)),
                      ("undel_support_only", ub.ring_direction.eq("gain") & ub.undel_support.eq(True) & ub.del_support.eq(False)),
                      ("p3_support", ub.ring_direction.eq("gain") & ub.p3_support.eq(True))]:
        s = ub[sel]
        act = s[s.ctrl_ac.eq(True)]
        oth = s[s.ctrl_ac.eq(False)]
        out.append({"frame": "ub_gain_summits", "set": lab_, "n": len(s), "mean_total_adult": s.total_adult.mean(),
                    "minus_ring_below_cutoff": s.total_adult.mean() - base,
                    "n_ctrl_ac": len(act), "mean_total_adult_ctrl_ac": act.total_adult.mean(),
                    "n_other": len(oth), "mean_total_adult_other": oth.total_adult.mean(),
                    "n_ring_peaks": s.ring_source_row.nunique()})
    out.append({"frame": "ub_gain_summits", "set": "ring_below_cutoff", "n": int((ub.ring_direction == "other").sum()),
                "mean_total_adult": base})
    rp = x[x.panel == "ring"]
    for lab_, sel in [("ring_gain_756", rp.direction.eq("gain")), ("del_support", rp.direction.eq("gain") & rp.del_support.eq(True)),
                      ("not_del_support", rp.direction.eq("gain") & rp.del_support.eq(False)),
                      ("del_support_strict", rp.direction.eq("gain") & rp.del_support_strict.eq(True)),
                      ("ring_loss_1008", rp.direction.eq("loss")),
                      ("loss_del_support", rp.direction.eq("loss") & rp.del_support.eq(True)),
                      ("loss_not_del_support", rp.direction.eq("loss") & rp.del_support.eq(False))]:
        s = rp[sel]
        out.append({"frame": "ring_summits", "set": lab_, "n": len(s), "mean_total_adult": s.total_adult.mean(),
                    "n_ring_peaks": s.ring_source_row.nunique()})
    return pd.DataFrame(out), x


def valleys_sets(x):
    """Held-out core total interaction at RING1B-gain summits that were low-modification only at P12 (cut 30),
    reproducing valleys/fate.py's 'R_gain' x 'early_only' cell, then split by deleted-pair support."""
    pr = pd.read_parquet(PROP)
    fa = pd.read_parquet(VAL / "fate_assignments.parquet")
    rp = x[x.panel == "ring"][["row", "direction", "del_support", "del_support_strict", "undel_support", "in_cre"]]
    rows = []
    pr = pr.reset_index(drop=True)
    rings = pr[pr.panel == "ring"].copy()
    rings = rings.merge(rp, on="row", how="left", validate="1:1", suffixes=("", "_x"))
    for early in [1, 2]:
        for late in [1, 2]:
            st = fa[(fa.panel == "ring") & (fa.cut == 30) & (fa.early == early) & (fa.late == late)][["row", "state"]]
            z = rings.merge(st, on="row", validate="1:1")
            b = z[f"core_adult_total_B{3 - late}_d"].to_numpy()
            d = z[f"core_P12_total_B{3 - early}_d"].to_numpy()
            z["interaction"] = b - d
            eo = z.state.isin(["retained_part", "no_remnant"])
            gain = z.ring_direction.eq("gain") if "ring_direction" in z else z.direction.eq("gain")
            for lab_, sel in [("R_gain", gain), ("R_gain_del_support", gain & z.del_support.eq(True)),
                              ("R_gain_not_del_support", gain & z.del_support.eq(False)),
                              ("R_gain_del_support_strict", gain & z.del_support_strict.eq(True)),
                              ("R_below", z.ring_direction.eq("other") if "ring_direction" in z else z.direction.eq("other"))]:
                s = z[sel]
                rows.append({"early": early, "late": late, "set": lab_, "n": len(s), "n_early_only": int(eo[sel].sum()),
                             "frac_early_only": eo[sel].mean(), "interaction_early_only": s.interaction[eo[sel]].mean(),
                             "interaction_all": s.interaction.mean()})
    V = pd.DataFrame(rows)
    return V


def polycomb_sites(t):
    """polycomb/ring.md: 19/54 newly H3K27me3-marked H2AK119ub-gain summits vs 75/4,698 others have the summit
    base in a 3rep RING1B gain peak. Re-express with deleted-pair support of that peak."""
    s = pd.read_csv("/data2/codex/research/investigations/polycomb/results/ring_site_support.tsv.gz", sep="\t",
                    usecols=["landmark", "chrom", "center", "relative_new", "ring_gain"])
    g = t[t.call == "gain"][["Peak_Chr", "Peak_Start", "Peak_End", "del_support", "del_support_strict", "undel_support"]]
    s["peak_del_support"] = False; s["peak_del_support_strict"] = False; s["in_gain_peak"] = False
    for r in g.itertuples():
        hit = (s.chrom == r.Peak_Chr) & (s.center >= r.Peak_Start - 1) & (s.center < r.Peak_End)
        s.loc[hit, "in_gain_peak"] = True
        s.loc[hit, "peak_del_support"] = bool(r.del_support)
        s.loc[hit, "peak_del_support_strict"] = bool(r.del_support_strict)
    assert (s.in_gain_peak == s.ring_gain).all(), "summit-in-gain-peak mapping disagrees with Astra's ring_gain"
    rows = []
    for new, grp in s.groupby("relative_new"):
        rows.append({"relative_new": new, "n": len(grp), "ring_gain": int(grp.ring_gain.sum()),
                     "ring_gain_del_support": int(grp.peak_del_support.sum()),
                     "ring_gain_del_support_strict": int(grp.peak_del_support_strict.sum())})
    return pd.DataFrame(rows)


def main():
    t = peak_table()
    t.to_csv(RES / "ring1b_peaks_pair_effects.tsv.gz", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 260)
    S = summarize_calls(t)
    S.to_csv(RES / "ring1b_calls_pair_support.tsv", sep="\t", index=False, float_format="%.4f")
    print(S.round(3).T.to_string())
    F = refit_counts(t)
    F.to_csv(RES / "ring1b_refit_call_counts.tsv", sep="\t", index=False)
    print(F.to_string(index=False))
    # correlation of centered per-pair LFC across all peaks and across called peaks
    for name, sel in [("all peaks", np.ones(len(t), bool)), ("lab calls", t.call.ne("other").to_numpy()),
                      ("non-differential", t.call.eq("other").to_numpy())]:
        print(name, "\n", t.loc[sel, [f"clfc_{p}" for p in PAIRS]].corr().round(3).to_string())
    D, x = ring_dna_sets(t)
    D.to_csv(RES / "ring_dna_sets_by_support.tsv", sep="\t", index=False, float_format="%.4f")
    print(D.round(3).to_string(index=False))
    P = polycomb_sites(t)
    P.to_csv(RES / "polycomb_sites_by_support.tsv", sep="\t", index=False)
    print(P.to_string(index=False))
    V = valleys_sets(x)
    V.to_csv(RES / "valleys_sets_by_support.tsv", sep="\t", index=False, float_format="%.4f")
    print(V.round(3).to_string(index=False))
    print(V.groupby("set")[["n", "n_early_only", "frac_early_only", "interaction_early_only", "interaction_all"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
