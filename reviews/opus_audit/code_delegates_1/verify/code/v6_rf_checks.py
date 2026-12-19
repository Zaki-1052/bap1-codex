# research/reviews/opus_audit/code_delegates_1/verify/code/v6_rf_checks.py
"""Verifier step V6: non-N fractions behind F3 and F6.
F6: mean non-N fraction (rf) of quiet bins (labels 0/1, the bins null windows are built from) genome-wide,
    i.e. the expected ratio of true readable bp to L*50 for uniformly placed null windows.
F3: fraction of non-N bases over all bins of the 15,000 lab_trace quiet windows and of the H3K27me3 late
    regions (bins [start//50, (end-1)//50+1)), i.e. how much 'density per bin' understates density per
    readable base in each set.
"""
import time
import numpy as np, pandas as pd
BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
V = "/data2/codex/work/scratch/opus_audit/code_delegates_1_verify"
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start")
num = den = 0.0
for i in range(1, 20):
    lab, rf = z[f"lab_chr{i}"], z[f"rf_chr{i}"].astype(np.float64)
    q = (lab == 0) | (lab == 1)
    num += rf[q].sum(); den += q.sum()
print("F6: mean rf over quiet bins (labels 0/1), bin-weighted:", round(num / den, 4), "bins", int(den))
for st in ["quietwin", "me3late"]:
    r = pd.read_csv(f"{V}/v2_regions_{st}.tsv.gz", sep="\t")
    fr = []
    for c, sub in r.groupby("chrom"):
        rf = z[f"rf_{c}"].astype(np.float64)
        cs = np.concatenate([[0], np.cumsum(rf)])
        b0 = sub.start.to_numpy(np.int64) // BIN
        b1 = np.minimum((sub.end.to_numpy(np.int64) - 1) // BIN + 1, rf.size)
        fr.append((cs[b1] - cs[b0]) / (b1 - b0))
    fr = np.concatenate(fr)
    print(f"F3: {st} mean non-N fraction over region bins {fr.mean():.4f}; median {np.median(fr):.4f}; n {fr.size}")
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done")
