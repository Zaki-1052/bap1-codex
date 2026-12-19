# research/reviews/opus_audit/upstream/verify/code/pc1_orientation.py
"""Verifier spot check (UP5 note): sign of Spearman rho between pc1_bins.parquet PC1 columns and
control H3K27ac consensus bp per 25 kb bin, per chromosome."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet")
print("columns:", list(pc.columns))
ac = pd.read_csv("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed",
                 sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
cols = [c for c in pc.columns if pc[c].dtype.kind == "f" and c not in ("start", "end")]
rows = []
for c in [f"chr{i}" for i in range(1, 20)]:
    p = pc[pc.chrom == c].copy()
    a = ac[ac.chrom == c]
    cov = np.zeros(int(p.end.max()) // 50 + 1, dtype=np.int64)
    for s, e in zip(a.start, a.end):
        cov[s // 50:(e + 49) // 50] += 1
    bp = np.array([(cov[s // 50:e // 50] > 0).sum() for s, e in zip(p.start, p.end)])
    for col in cols:
        ok = p[col].notna()
        rows.append({"chrom": c, "col": col, "rho": spearmanr(p[col][ok], bp[ok.to_numpy()]).statistic})
R = pd.DataFrame(rows)
R.to_csv("results/pc1_orientation_spot.tsv", sep="\t", index=False)
print(R.groupby("col").rho.agg(["min", "median", "max", lambda x: int((x > 0).sum()), "count"]).to_string())
