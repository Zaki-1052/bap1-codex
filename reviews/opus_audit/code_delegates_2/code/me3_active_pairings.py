# research/reviews/opus_audit/code_delegates_2/code/me3_active_pairings.py
"""Adult H3K27me3: active∩ub-up vs active∩no-call raw log2 share ratios under both 2025-04-01 pairings,
and the domain (me3_only) share ratio per pair, from the independent recount (results/recount_cells.tsv)."""
import itertools
import numpy as np, pandas as pd
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]; OV = ["none", "up", "down", "invariant"]
C = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/results/recount_cells.tsv", sep="\t", dtype={"date": str})
C = C[C.assay == "H3K27me3_adult"].copy()
tot = sum(C[f"n_{c}__{o}"] for c in CLS7 for o in OV)
C["au"] = C["n_active__up"] / tot; C["an"] = C["n_active__none"] / tot
C["me3"] = sum(C[f"n_me3_only__{o}"] for o in OV) / tot
C["quiet"] = sum(C[f"n_{c}__{o}"] for c in ["quiet_inter", "quiet_genic"] for o in OV) / tot
fixed = [("H3K27me3LateCtrl1", "H3K27me3LateMut1"), ("H3K27me3LateCtrl2", "H3K27me3LateMut2")]
rows = []
for alt in [False, True]:
    pairs = fixed + ([("H3K27me3LateCtrl3", "H3K27me3LateMut3"), ("H3K27me3LateCtrl4", "H3K27me3LateMut4")] if not alt else
                     [("H3K27me3LateCtrl3", "H3K27me3LateMut4"), ("H3K27me3LateCtrl4", "H3K27me3LateMut3")])
    for c, m in pairs:
        x, y = C[C["sample"] == c].iloc[0], C[C["sample"] == m].iloc[0]
        rows.append(dict(pairing="alternative" if alt else "original", ctrl=c, mut=m,
                         active_up=np.log2(y.au / x.au), active_none=np.log2(y.an / x.an),
                         up_minus_none=np.log2(y.au / x.au) - np.log2(y.an / x.an),
                         me3_only=np.log2(y.me3 / x.me3), me3_minus_quiet=np.log2(y.me3 / x.me3) - np.log2(y.quiet / x.quiet)))
D = pd.DataFrame(rows)
D.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/results/me3_active_pairings.tsv", sep="\t", index=False, float_format="%.4f")
print(D.round(3).to_string(index=False))
print(D.groupby("pairing")[["active_up", "active_none", "up_minus_none", "me3_only", "me3_minus_quiet"]].agg(["mean", lambda v: int((v < 0).sum())]).round(3).to_string())
