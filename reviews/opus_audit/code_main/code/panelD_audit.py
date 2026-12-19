# research/reviews/opus_audit/code_main/code/panelD_audit.py
"""Audit of panel D (figure_main.py) and temporal_order/code/level_strata.py, outputs to this folder only.

1. Reproduce panel D exactly (results/figure_panelD.tsv).
2. level_strata.py stratifies H3K27ac effects on control H3K27ac level computed from ALL adult
   control ac libraries and measures the ac effect on ALL dates (same control libraries in both),
   so its ac column carries regression to the mean. Compare with the held-out version (panel D).
3. Pseudocount sensitivity of panel D (0.1, 0.5, 2 counts per library) and a ratio-of-sums version
   (sum of decile counts over summed readable totals within date; mean over dates).
Usage: python panelD_audit.py IN_DIR OUT_PREFIX [ORIGINAL_PANEL_D.tsv]
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
ORIG = sys.argv[3] if len(sys.argv) > 3 else None
PC = pd.read_csv(f"{IN}/peak_counts.tsv.gz", sep="\t", index_col=0)
LB = pd.read_csv(f"{IN}/libraries.tsv", sep="\t", dtype={"date": str})
EE = pd.read_csv(f"{IN}/element_effects.tsv.gz", sep="\t", index_col=0)
EE = EE[EE.base_ok]
C = PC.loc[EE.index]
tot = LB.set_index("name").readable_total
acL = LB[(LB.mark == "ac") & (LB.age == "adult")]
ubL = LB[(LB.mark == "ub") & (LB.age == "adult")]


def eff(X, nm):
    s_ = LB[LB.name.isin(nm)]; v = []
    for _, g_ in s_.groupby("date"):
        if set(g_.genotype) != {"ctrl", "mut"}:
            continue
        v.append(np.log2(X[g_[g_.genotype == "mut"].name].mean(axis=1)) - np.log2(X[g_[g_.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(v, axis=1).mean(axis=1)


def ros(q, nm):
    """per decile: mean over dates of log2(sum mut counts / sum mut totals) - same for ctrl."""
    s_ = LB[LB.name.isin(nm)]; v = []
    for _, g_ in s_.groupby("date"):
        if set(g_.genotype) != {"ctrl", "mut"}:
            continue
        r = {}
        for geno in ["mut", "ctrl"]:
            n = list(g_[g_.genotype == geno].name)
            r[geno] = C[n].sum(axis=1).groupby(q).sum() / tot[n].sum()
        v.append(np.log2(r["mut"] / r["ctrl"]))
    return pd.concat(v, axis=1).mean(axis=1)


out = []
for pc in [0.5, 0.1, 2.0]:
    X = (C + pc) / tot * 1e6
    ub_all = eff(X, list(ubL.name))
    curves, curves_ros = [], []
    for dsel in sorted(acL.date.unique()):
        lvl = np.log2(X[acL[(acL.date == dsel) & (acL.genotype == "ctrl")].name].mean(axis=1))
        q = pd.qcut(lvl, 10, labels=False)
        ac_h = eff(X, list(acL[acL.date != dsel].name))
        curves.append(pd.DataFrame({"q": q, "ub": ub_all, "ac": ac_h}).groupby("q").mean())
        if pc == 0.5:
            curves_ros.append(pd.DataFrame({"ub": ros(q, list(ubL.name)), "ac": ros(q, list(acL[acL.date != dsel].name))}))
    S = sum(curves) / len(curves)
    out.append(S.assign(version=f"panelD_heldout_pc{pc}").reset_index())
    if pc == 0.5:
        Sr = sum(curves_ros) / len(curves_ros)
        Sr.index.name = "q"
        out.append(Sr.assign(version="panelD_heldout_ratio_of_sums").reset_index())
        # level_strata.py version: level from all control ac libraries, ac effect from all dates (not held out)
        lvl_all = np.log2(X[list(acL[acL.genotype == "ctrl"].name)].mean(axis=1))
        q_all = pd.qcut(lvl_all, 10, labels=False)
        ac_all = eff(X, list(acL.name))
        out.append(pd.DataFrame({"q": q_all, "ub": ub_all, "ac": ac_all}).groupby("q").mean().assign(version="level_strata_style_not_heldout").reset_index())
D = pd.concat(out)
D.to_csv(f"{OUT}.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(datetime.now(timezone.utc).isoformat())
print(D.pivot_table(index="q", columns="version", values=["ub", "ac"]).round(3).to_string())
if ORIG:
    O = pd.read_csv(ORIG, sep="\t", index_col=0)
    mine = D[D.version == "panelD_heldout_pc0.5"].set_index("q")
    print("max abs diff vs original panel D:", float((O[["ub", "ac"]] - mine[["ub", "ac"]]).abs().max().max()))
