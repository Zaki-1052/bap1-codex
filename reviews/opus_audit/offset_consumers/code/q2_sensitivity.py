# research/reviews/opus_audit/offset_consumers/code/q2_sensitivity.py
"""Q2 sensitivity: the ref H2AK119ub pair is one control (numbered ctrl4) and one mutant (numbered mut2) library,
so its factor (-0.152 from totals) carries the depth-total noise of a single pair (ATAC-based SD ~0.10 log2).
Recompute the dPC1-dK119ub span/anchor correlations for factors spanning that uncertainty and the 6v6 mean (-0.276)."""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]
M = pd.read_csv("/data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/results/f1_tad_pc1.csv")
rows = []
for o in [0.0, -0.05, -0.152, -0.25, -0.276, -0.35]:
    for scope in ["span", "anchor"]:
        d = M[f"K119ub_{scope}_mut"] / 2 ** o - M[f"K119ub_{scope}_ctrl"]
        ok = d.notna() & M.delta_PC1.notna()
        rows.append(dict(offset_removed=o, scope=scope, pearson=stats.pearsonr(M.delta_PC1[ok], d[ok])[0],
                         spearman=stats.spearmanr(M.delta_PC1[ok], d[ok])[0], n_gain=int((d > 0).sum()), n=int(ok.sum())))
R = pd.DataFrame(rows); R.to_csv(HERE / "results/q2_sensitivity.tsv", sep="\t", index=False, float_format="%.4g")
print(R.to_string())
