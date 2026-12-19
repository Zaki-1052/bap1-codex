# research/reviews/opus_audit/me3_matching/code/reproduce.py
"""Step 1: reproduce the O1 class x overlay cells for adult H3K27me3 from per-segment counts,
compare with class_overlay_counts.tsv / class_overlay_pair_effects.tsv, and report the per-pair
active__up and active__none (and invariant, down) effects plus the up-minus-comparator excess."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching")
ORIG = Path("/data2/codex/research/investigations/ub_composition/other_assays/results")
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OVL = ["none", "up", "down", "invariant"]

S = pd.read_parquet(SCR / "segments.parquet")
M = pd.read_csv(HERE / "manifests/libraries.tsv", sep="\t", dtype=str)
me3 = M[(M.assay == "H3K27me3") & (M.stage == "adult")]
orig = pd.read_csv(ORIG / "class_overlay_counts.tsv", sep="\t")
orig = orig[orig.assay == "H3K27me3_adult"].set_index("sample")
rows, maxdiff = [], 0
for r in me3.itertuples():
    c = np.load(SCR / f"counts/{r.library}.npy")
    summ = pd.read_csv(SCR / f"counts/{r.library}.summary.tsv", sep="\t").iloc[0]
    cell = pd.Series(c, index=S.index).groupby([S.lab, S.ovl]).sum()
    if int(cell.sum()) != int(summ.readable_total):
        raise RuntimeError("segment sum != readable total")
    o = orig.loc[r.library]
    d = abs(int(summ.readable_total) - int(o.readable_total))
    for a, cl in enumerate(CLASSES):
        for b, ov in enumerate(OVL):
            mine = int(cell.get((a, b), 0))
            d = max(d, abs(mine - int(o[f"n_{cl}__{ov}"])))
            rows.append(dict(library=r.library, genotype=r.genotype, pair=o.pair, cell=f"{cl}__{ov}", n=mine,
                             n_orig=int(o[f"n_{cl}__{ov}"]), readable=int(summ.readable_total)))
    maxdiff = max(maxdiff, d)
T = pd.DataFrame(rows)
T.to_csv(HERE / "results/reproduce_cells.tsv", sep="\t", index=False)
print("max absolute count difference vs class_overlay_counts.tsv:", maxdiff)
T["share"] = T.n / T.readable
W = T.pivot_table(index=["pair", "cell"], columns="genotype", values="share").reset_index()
W["log2_mut_ctrl"] = np.log2(W.mut / W.ctrl)
E = W.pivot(index="pair", columns="cell", values="log2_mut_ctrl")
keep = ["active__up", "active__none", "active__invariant", "active__down", "quiet_inter__up", "quiet_genic__up",
        "flank__up", "ub_other__up", "flank__none", "ub_other__none", "ub_other__invariant"]
E = E[keep]
E["excess_up_minus_none"] = E.active__up - E.active__none
E["excess_up_minus_invariant"] = E.active__up - E.active__invariant
E.loc["mean"] = E.mean()
E.round(4).to_csv(HERE / "results/reproduce_pair_effects.tsv", sep="\t")
pe = pd.read_csv(ORIG / "class_overlay_pair_effects.tsv", sep="\t")
pe = pe[pe.assay == "H3K27me3_adult"].set_index("pair")
print("max |mine - original| on the 11 cells:", float((E.drop("mean")[keep] - pe[keep]).abs().max().max()))
pd.set_option("display.width", 250)
print(E.round(3).T.to_string())
