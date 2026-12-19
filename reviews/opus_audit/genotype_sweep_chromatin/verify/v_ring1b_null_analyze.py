# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_ring1b_null_analyze.py
"""Calibrate the RING1B direct contrast (i2+i4 vs i6, and vs i6+i10; flank B; ns key as in
v_atac_null.py counting) against 3,000 random autosomal loci with the Bap1 geometry.
At Bap1 (ns): i2+i4 core 6 / flank B 21; i6 2/33; i10 1/24.
Reports, at count-matched null loci, how often the contrast reaches the Bap1 sample OR and the
Bap1 one-sided Fisher p (greater), i.e. whether the exact test is calibrated in these
41-81% duplicate libraries."""
import numpy as np, pandas as pd, time
from scipy.stats import fisher_exact
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
d = pd.read_csv("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/ring1b_null.tsv", sep="\t")
w = d.pivot_table(index="locus", columns="library", values=["core", "flankB"], aggfunc="sum")
A = ["RING1B_260810_i2_mut", "RING1B_260810_i4_mut"]
for name, B, bap1 in [("i2+i4 vs i6 (260810 only)", ["RING1B_260810_i6_mut"], (6, 21, 2, 33)),
                      ("i2+i4 vs i6+i10", ["RING1B_260810_i6_mut", "RING1B_260430_i10_mut"], (6, 21, 3, 57))]:
    a, b = w["core"][A].sum(1), w["flankB"][A].sum(1)
    c, e = w["core"][B].sum(1), w["flankB"][B].sum(1)
    obs_or = (bap1[0] / bap1[1]) / (bap1[2] / bap1[3])
    obs_p = fisher_exact([[bap1[0], bap1[1]], [bap1[2], bap1[3]]], alternative="greater")[1]
    for lab, k in [("count-matched (A total 15-45, B total 20-80)", (a + b).between(15, 45) & (c + e).between(20, 80)),
                   ("A total >= 15 and B total >= 20", ((a + b) >= 15) & ((c + e) >= 20))]:
        idx = k[k].index
        ps = np.array([fisher_exact([[a[i], b[i]], [c[i], e[i]]], alternative="greater")[1] for i in idx])
        ors = ((a[idx] + .5) / (b[idx] + .5)) / ((c[idx] + .5) / (e[idx] + .5))
        print(f"{name} | {lab}: n={len(idx)}; Bap1 sample OR {obs_or:.2f}, one-sided p {obs_p:.4f}; "
              f"null frac OR>={obs_or:.2f}: {np.mean(ors >= obs_or):.3f}; null frac p<={obs_p:.4f}: {np.mean(ps <= obs_p):.3f}; "
              f"null frac p<=0.05: {np.mean(ps <= 0.05):.3f}; median null OR {np.median(ors):.2f}")
