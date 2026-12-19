# research/reviews/opus_audit/rederive_offsets_background/code/compare_labels.py
"""Cross-tabulate my blind class labels against the shared labels_50bp.npz (declared shared input).
Only reads the npz arrays; no Opus code. Reports the bin-level agreement."""
import sys, time
import numpy as np, pandas as pd
mine = np.load(sys.argv[1]); theirs = np.load(sys.argv[2])
tab = np.zeros((8, 8), dtype=np.int64)
for i in range(1, 20):
    a = mine[f"cls_chr{i}"].astype(np.int64); b = theirs[f"lab_chr{i}"].astype(np.int64)
    if a.size != b.size: raise ValueError(f"chr{i} size {a.size} vs {b.size}")
    tab += np.bincount(a * 8 + b, minlength=64).reshape(8, 8)
names = ["unreadable","me3_only","bivalent","active","ub_other","flank","quiet_genic","quiet_inter"]
df = pd.DataFrame(tab, index=[f"mine_{n}" for n in names], columns=[f"npz_{k}" for k in range(8)])
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
print(df.to_string())
best = tab.argmax(axis=1)
agree = sum(tab[i, best[i]] for i in range(8)) / tab.sum()
print("best npz code per my class:", dict(zip(names, best.tolist())), "bin agreement", round(float(agree), 6))
