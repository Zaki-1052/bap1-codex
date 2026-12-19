# research/reviews/opus_audit/code_main/code/temporal_audit.py
"""Audit of research/investigations/temporal_order/code/temporal.py (O2) without changing the original.

Reads a peak-count matrix and library table with the same layout as temporal_order/results/
(peak_counts.tsv.gz, libraries.tsv) and recomputes, for every one of the 36 selection splits:
  1. the original estimator (reproduction; compared with heldout_groups.tsv when --check is given);
  2. ctrl_dev with *held-out-date* adult controls only (the original uses all adult controls,
     including the controls of the selection dates, so selection on sel_ub >= 0.5 / sel_ac <= -0.5
     leaks into ctrl_dev through regression to the mean);
  3. ctrl_dev from the *selection-date* controls only (shows the direction of the leak);
  4. pseudocount sensitivity of the per-element P12 effects (0.1, 0.5, 2 counts per library);
  5. a ratio-of-sums group estimator (log2 of summed group counts over summed readable totals,
     within date, mean over dates), which does not depend on a pseudocount.
It also flags whether the shared collection date 2024-01-03 (an H2AK119ub and an H3K27ac date with the
same birth date and sex, probably the same animals) sits on the selection side for one mark and the
held-out side for the other.
Usage: python temporal_audit.py IN_DIR OUT_PREFIX [--check ORIGINAL_HELDOUT_GROUPS.tsv]
"""
import itertools
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
CHECK = sys.argv[sys.argv.index("--check") + 1] if "--check" in sys.argv else None
SHARED = "2024-01-03"

C = pd.read_csv(f"{IN}/peak_counts.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(f"{IN}/libraries.tsv", sep="\t", dtype={"date": str})
tot = L.set_index("name").readable_total


def cpm(pc):
    return (C + pc) / tot * 1e6


def names(mark, age, dates=None, geno=None):
    s = L[(L.mark == mark) & (L.age == age)]
    if dates is not None:
        s = s[s.date.isin(dates)]
    if geno is not None:
        s = s[s.genotype == geno]
    return list(s.name)


def effect(X, nm):
    """Original estimator: mean over dates of log2(mean mut) - log2(mean ctrl), per element."""
    sub = L[L.name.isin(nm)]
    vals = []
    for _, g in sub.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        vals.append(np.log2(X[g[g.genotype == "mut"].name].mean(axis=1)) - np.log2(X[g[g.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(vals, axis=1).mean(axis=1)


def group_ros(mask, nm):
    """Ratio of sums over the elements of a group, within date; mean over dates."""
    sub = L[L.name.isin(nm)]
    vals = []
    for _, g in sub.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        r = {}
        for geno in ["mut", "ctrl"]:
            n = list(g[g.genotype == geno].name)
            r[geno] = C.loc[mask, n].to_numpy().sum() / tot[n].sum()
        vals.append(np.log2(r["mut"] / r["ctrl"]))
    return float(np.mean(vals))


def dev(X, mark, adult_dates=None):
    a = X[names(mark, "adult", adult_dates, "ctrl")].mean(axis=1)
    p = X[names(mark, "P12", None, "ctrl")].mean(axis=1)
    return np.log2(a) - np.log2(p)


X5 = cpm(0.5)
Xs = {pc: cpm(pc) for pc in [0.1, 2.0]}
ub_dates = sorted(L[(L.mark == "ub") & (L.age == "adult")].date.unique())
ac_dates = sorted(L[(L.mark == "ac") & (L.age == "adult")].date.unique())
ub_splits = list(itertools.combinations(ub_dates, 2))
ac_splits = list(itertools.combinations(ac_dates, 1)) + list(itertools.combinations(ac_dates, 2))
p12_ub = effect(X5, names("ub", "P12")); p12_ac = effect(X5, names("ac", "P12"))
p12_alt = {pc: (effect(Xs[pc], names("ub", "P12")), effect(Xs[pc], names("ac", "P12"))) for pc in Xs}
dev_all = {m: dev(X5, m) for m in ["ub", "ac"]}
base_ok = (C[names("ub", "adult")].sum(axis=1) >= 60) & (C[names("ac", "adult")].sum(axis=1) >= 60)
rows = []
for su in ub_splits:
    hu = tuple(d for d in ub_dates if d not in su)
    for sa in ac_splits:
        ha = tuple(d for d in ac_dates if d not in sa)
        sel_ub, sel_ac = effect(X5, names("ub", "adult", su)), effect(X5, names("ac", "adult", sa))
        hold_ub, hold_ac = effect(X5, names("ub", "adult", hu)), effect(X5, names("ac", "adult", ha))
        dev_h = {"ub": dev(X5, "ub", hu), "ac": dev(X5, "ac", ha)}
        dev_s = {"ub": dev(X5, "ub", su), "ac": dev(X5, "ac", sa)}
        groups = {
            "canonical_ubUp_acDown": (sel_ub >= 0.5) & (sel_ac <= -0.5),
            "ubUp_acFlat": (sel_ub >= 0.5) & (sel_ac.abs() < 0.15),
            "acDown_ubFlat": (sel_ac <= -0.5) & (sel_ub.abs() < 0.15),
            "ubUp_acUp": (sel_ub >= 0.5) & (sel_ac >= 0.5),
            "neither": (sel_ub.abs() < 0.15) & (sel_ac.abs() < 0.15),
        }
        shared_side = ("opposite" if ((SHARED in su) != (SHARED in sa)) else "same")
        for gname, mask in groups.items():
            mask = mask & base_ok
            n = int(mask.sum())
            if n < 20:
                continue
            rows.append({
                "ub_sel": "|".join(su), "ac_sel": "|".join(sa), "group": gname, "n": n,
                "shared_date_side": shared_side,
                "adult_ub_heldout": hold_ub[mask].mean(), "adult_ac_heldout": hold_ac[mask].mean(),
                "p12_ub": p12_ub[mask].mean(), "p12_ac": p12_ac[mask].mean(),
                "ctrl_dev_ub": dev_all["ub"][mask].mean(), "ctrl_dev_ac": dev_all["ac"][mask].mean(),
                "ctrl_dev_ub_heldout_ctrls": dev_h["ub"][mask].mean(), "ctrl_dev_ac_heldout_ctrls": dev_h["ac"][mask].mean(),
                "ctrl_dev_ub_selection_ctrls": dev_s["ub"][mask].mean(), "ctrl_dev_ac_selection_ctrls": dev_s["ac"][mask].mean(),
                "p12_ub_pc0.1": p12_alt[0.1][0][mask].mean(), "p12_ac_pc0.1": p12_alt[0.1][1][mask].mean(),
                "p12_ub_pc2": p12_alt[2.0][0][mask].mean(), "p12_ac_pc2": p12_alt[2.0][1][mask].mean(),
                "adult_ub_heldout_ros": group_ros(mask, names("ub", "adult", hu)),
                "adult_ac_heldout_ros": group_ros(mask, names("ac", "adult", ha)),
                "p12_ub_ros": group_ros(mask, names("ub", "P12")), "p12_ac_ros": group_ros(mask, names("ac", "P12")),
            })
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}_groups.tsv", sep="\t", index=False)
cols = [c for c in R.columns if c not in ("ub_sel", "ac_sel", "group", "shared_date_side")]
S = R.groupby("group")[cols].agg(["mean", "min", "max"])
S.to_csv(f"{OUT}_summary.tsv", sep="\t")
pd.set_option("display.width", 250)
print(datetime.now(timezone.utc).isoformat())
print(R.groupby("group")[cols].mean().round(3).T.to_string())
print("\nby shared-date side (canonical):")
print(R[R.group == "canonical_ubUp_acDown"].groupby("shared_date_side")[["n", "adult_ub_heldout", "adult_ac_heldout", "p12_ub", "p12_ac"]].agg(["mean", "count"]).round(3).to_string())
if CHECK:
    O = pd.read_csv(CHECK, sep="\t", dtype=str).dropna()
    m = O.merge(R, on=["ub_sel", "ac_sel", "group"], suffixes=("_orig", ""))
    diffs = {c: float(np.max(np.abs(m[f"{c}_orig"].astype(float) - m[c]))) for c in
             ["adult_ub_heldout", "adult_ac_heldout", "p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]}
    print("\nreproduction vs original heldout_groups.tsv: rows", len(m), "of", len(O), "max abs diff", diffs)
