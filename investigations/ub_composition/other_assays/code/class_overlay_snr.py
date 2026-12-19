# research/investigations/ub_composition/other_assays/code/class_overlay_snr.py
"""Signal-to-noise diagnostic at the level of class x overlay cells (reads class_overlay_counts.tsv).

Same model as snr_diagnostic.py: R_cell = (s_mut - t)/(s_ctrl - t), adj = log2(R_cell / R_quiet), with
quiet = all quiet_inter and quiet_genic cells. Cells whose control enrichment over territory is below
1.5 in a pair get adj = NaN for that pair (not interpretable; inverted sign when depleted).
Outputs results/class_overlay_snr.tsv (per pair) and prints means.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
CELLS = ["me3_only__down", "me3_only__invariant", "me3_only__none", "me3_only__up", "bivalent__down", "bivalent__none",
         "active__up", "active__invariant", "active__none", "active__down", "ub_other__up", "ub_other__invariant",
         "ub_other__down", "ub_other__none"]


def main():
    S = pd.read_csv(HERE / "results/class_overlay_counts.tsv", sep="\t", dtype={"pair": str})
    T = pd.read_csv(HERE / "results/class_overlay_territory.tsv", sep="\t")
    t = {f"{r['class']}__{r.overlay}": r.territory_share for _, r in T.iterrows()}
    t["quiet"] = sum(v for k, v in t.items() if k.startswith("quiet"))
    cells = [c[2:] for c in S.columns if c.startswith("n_")]
    sh = S[[f"n_{c}" for c in cells]].div(S.readable_total, axis=0)
    sh.columns = cells
    sh["quiet"] = sh[[c for c in cells if c.startswith("quiet")]].sum(axis=1)
    sh = pd.concat([S[["assay", "sample", "genotype", "pair"]], sh], axis=1)
    rows = []
    for (a, p), sub in sh.groupby(["assay", "pair"]):
        c, m = sub[sub.genotype == "ctrl"].iloc[0], sub[sub.genotype == "mut"].iloc[0]
        rq = (m.quiet - t["quiet"]) / (c.quiet - t["quiet"])
        r = {"assay": a, "pair": p, "R_quiet": rq}
        for k in CELLS:
            e = c[k] / t[k]
            R = (m[k] - t[k]) / (c[k] - t[k])
            r[f"e_ctrl__{k}"] = e
            r[f"raw__{k}"] = np.log2(m[k] / c[k])
            r[f"adj__{k}"] = np.log2(R / rq) if (e >= 1.5 and R > 0 and rq > 0) else np.nan
        rows.append(r)
    D = pd.DataFrame(rows)
    D.to_csv(HERE / "results/class_overlay_snr.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    for a, sub in D.groupby("assay"):
        print(f"\n=== {a}")
        print("raw mean:", sub[[f"raw__{k}" for k in CELLS]].mean().round(3).to_dict())
        print("adj mean (n pairs with e>=1.5):", {k: (round(sub[f'adj__{k}'].mean(), 3), int(sub[f'adj__{k}'].notna().sum()))
                                                  for k in CELLS})
        print("control enrichment range:", {k: (round(sub[f'e_ctrl__{k}'].min(), 2), round(sub[f'e_ctrl__{k}'].max(), 2))
                                            for k in CELLS})


if __name__ == "__main__":
    main()
