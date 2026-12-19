# research/investigations/ub_composition/lab_trace/code/analyze_trace.py
"""Summaries of trace_rnorm.py outputs.

1. factors.tsv       per-library scaling: (a) the last lab run's factor, read from the input/rnorm bigwig
                     ratio (observed) and recomputed with the lab quantile rule on the input tracks;
                     (b) the effective cumulative scale of each plotted track against read depth:
                     total rnorm signal over readable autosomal bins / total fragment coverage there.
2. date_effects.tsv  per class, log2 mutant/control within collection date (mean of log2 over same-date
                     libraries, as in summarize.py), then mean over the four dates, on four scales:
                       share_frag_q30u  fragment-coverage share (unique MAPQ>=30), the primary's frame
                       share_frag_all   fragment-coverage share, all fragments
                       share_rnorm      share of the plotted track signal
                       lab_rnorm        plotted track signal itself (class sum), i.e. the lab's scale
                     lab_rnorm = share_rnorm + log2(total rnorm signal mut/ctrl), exactly.
3. threshold.tsv     where the bins at or above each library's 99th percentile fall (fractions).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
COUNTS = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"
OBSERVED_RATIO = {  # median rnorm/input on chr19 bins with input > 3 (ratio.py in the README)
    "Ctrl1": 1.0, "Ctrl2": 1.0402, "Ctrl3": 1.0, "Ctrl4": 1.0, "Ctrl5": 0.6458, "Ctrl6": 0.5716,
    "Mut1": 1.0, "Mut2": 1.0, "Mut3": 1.0202, "Mut4": 1.0, "Mut5": 0.5396, "Mut6": 0.4938,
}


def meta():
    c = pd.read_csv(COUNTS, sep="\t", dtype={"date": str})
    c["lib"] = c.public_name.str.replace("H2AK119ubLate", "", regex=False)
    return c.set_index("lib")[["srr", "date", "genotype", "n_all", "n_unique"]]


def with_groups(df):
    out = df.copy()
    out["quiet"] = out.quiet_inter + out.quiet_genic
    out["outside_peaks"] = out.quiet + out.flank
    out["readable_total"] = out[READABLE].sum(axis=1)
    return out


def date_effect(vals, m):
    """mean over dates of [mean log2 mut - mean log2 ctrl within date]; also per-date values."""
    rows = []
    for d, libs in m.groupby("date").groups.items():
        g = m.loc[libs, "genotype"]
        mut, ctl = [l for l in libs if g[l] == "mut"], [l for l in libs if g[l] == "ctrl"]
        rows.append({"date": d, **(np.log2(vals.loc[mut]).mean() - np.log2(vals.loc[ctl]).mean()).to_dict()})
    e = pd.DataFrame(rows).set_index("date")
    return e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", required=True)
    a = ap.parse_args()
    res = Path(a.res)
    m = meta()
    cs = pd.read_csv(res / "class_sums.tsv", sep="\t")
    qt = pd.read_csv(res / "quantiles.tsv", sep="\t")
    groups = READABLE + ["quiet", "outside_peaks", "ub_up", "ub_down", "ub_invariant", "readable_total"]

    # --- factors
    tab = {t: with_groups(cs[cs.type == t].set_index("lib")) for t in ["rnorm", "input", "frag_all", "frag_q30u"]}
    f = pd.DataFrame(index=m.index)
    f["date"], f["genotype"] = m.date, m.genotype
    q_in = qt[qt.type == "input"].set_index("lib")
    f["observed_rnorm_over_input"] = pd.Series(OBSERVED_RATIO)
    f["lab_rule_nf_on_input_tracks"] = q_in.nf_z99
    f["lab_rule_1_over_nf"] = 1 / q_in.nf_z99
    f["z99_rnorm_track"] = qt[qt.type == "rnorm"].set_index("lib").z99
    f["z99_frag_all_per_million"] = qt[qt.type == "frag_all"].set_index("lib").z99 / (m.n_all / 1e6)
    f["rnorm_total_readable"] = tab["rnorm"].readable_total
    f["frag_all_cov_readable"] = tab["frag_all"].readable_total
    f["frag_q30u_cov_readable"] = tab["frag_q30u"].readable_total
    f["rnorm_per_frag_all_cov"] = f.rnorm_total_readable / f.frag_all_cov_readable
    f["rnorm_per_frag_q30u_cov"] = f.rnorm_total_readable / f.frag_q30u_cov_readable
    # depth-scaled: rnorm signal per (coverage share) -> lab scale relative to a fixed-total frame
    f["rnorm_vs_depth_q30u"] = f.rnorm_total_readable / (f.frag_q30u_cov_readable / m.n_unique)
    f["rnorm_vs_depth_all"] = f.rnorm_total_readable / (f.frag_all_cov_readable / m.n_all)
    f.to_csv(res / "factors.tsv", sep="\t")

    # --- date effects on four scales
    out = []
    scales = {}
    for t in ["frag_q30u", "frag_all", "rnorm"]:
        d = tab[t][groups]
        share = d.div(d.readable_total, axis=0).drop(columns="readable_total")
        scales[f"share_{t}"] = share
    scales["lab_rnorm"] = tab["rnorm"][groups].drop(columns="readable_total")
    # 'readable_total' on the lab scale = the global offset
    scales["lab_rnorm"]["readable_total"] = tab["rnorm"].readable_total
    for name, v in scales.items():
        e = date_effect(v.loc[m.index], m)
        e.loc["mean_over_dates"] = e.mean()
        e.insert(0, "scale", name)
        out.append(e.reset_index())
    de = pd.concat(out)
    de.to_csv(res / "date_effects.tsv", sep="\t", index=False)

    # sensitivity: replace the 250514 Jan tracks by the December versions
    ex = with_groups(cs[cs.type == "extra"].set_index("lib"))
    alt = tab["rnorm"].copy()
    for k in ["Ctrl5", "Ctrl6", "Mut5", "Mut6"]:
        alt.loc[k] = ex.loc[f"{k}_dec"]
    v = alt[groups].copy()
    e = date_effect(v.loc[m.index], m)
    e.loc["mean_over_dates"] = e.mean()
    e.insert(0, "scale", "lab_rnorm_dec250514")
    vs = v.div(v.readable_total, axis=0).drop(columns="readable_total")
    e2 = date_effect(vs.loc[m.index], m)
    e2.loc["mean_over_dates"] = e2.mean()
    e2.insert(0, "scale", "share_rnorm_dec250514")
    pd.concat([e.reset_index(), e2.reset_index()]).to_csv(res / "date_effects_dec_sensitivity.tsv", sep="\t", index=False)

    # --- threshold location as fractions
    tl = pd.read_csv(res / "threshold_location.tsv", sep="\t")
    cls = [c for c in tl.columns if c.startswith("n_") and c not in ("n_bins",)]
    frac = tl[["type", "lib", "selection", "n_bins"]].copy()
    for c in cls:
        frac[c.replace("n_", "f_")] = tl[c] / tl.n_bins
    frac["genotype"] = frac.lib.str.startswith("Mut").map({True: "mut", False: "ctrl"})
    frac.to_csv(res / "threshold_fractions.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    print(f.round(4).to_string())
    print(de.round(3).to_string(index=False))
    print(frac.groupby(["type", "selection", "genotype"])[[c for c in frac.columns if c.startswith("f_")]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
