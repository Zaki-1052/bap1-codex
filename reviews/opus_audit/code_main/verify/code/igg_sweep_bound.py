# research/reviews/opus_audit/code_main/verify/code/igg_sweep_bound.py
"""CM-F7 check: extend the equal-background-fraction IgG-shape sweep (igg_background.py formula) to a fine grid
up to the largest b at which every non-quiet class keeps positive signal in BOTH genotypes."""
import numpy as np, pandas as pd
T = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/igg_class_shares.tsv", sep="\t", index_col=0)
cls = T.index.drop("quiet")
bc = (T.ub_ctrl / T.IgG_ctrl).drop("quiet"); bm = (T.ub_mut / T.IgG_ctrl).drop("quiet")
print("ctrl bound", round(bc.min(), 4), bc.idxmin(), "| mut bound", round(bm.min(), 4), bm.idxmin())
rows = []
for b in np.r_[np.arange(0, 0.60, 0.05), np.arange(0.60, bm.min(), 0.001)]:
    sc = (T.ub_ctrl - b * T.IgG_ctrl) / (1 - b); sm = (T.ub_mut - b * T.IgG_ctrl) / (1 - b)
    if (sc[cls] <= 0).any() or (sm[cls] <= 0).any():
        continue
    d = np.log2(sm / sc)
    rows.append({"b": round(b, 4), "me3_only": d["me3_only"], "quiet": d["quiet"], "me3_minus_quiet": d["me3_only"] - d["quiet"]})
S = pd.DataFrame(rows); print(S.round(3).to_string(index=False))
S.to_csv("/data2/codex/research/reviews/opus_audit/code_main/verify/results/igg_sweep_bound.tsv", sep="\t", index=False)
