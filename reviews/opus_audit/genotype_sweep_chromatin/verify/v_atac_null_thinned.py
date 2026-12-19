# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_atac_null_thinned.py
"""Count-matched null for ATAC_mut1 vs mut2-6 (prompted by the advisor: at Bap1 the mutant
reference has only 17 core fragments, at null loci ~100). Simulates the null 'mut1 is like
the other mutants' at Bap1-like counts: at null loci with flank-B counts near Bap1's
(mut1 flank B 150-300; mut2-6 flank B 300-560), binomially thin BOTH mut1 and mut2-6 core
counts by 0.19 (the pooled mutant retention), 200 replicates (seed 7), and report how often
the sample OR (core/flankB, mut1 over mut2-6) reaches >= 3.08, and the Fisher one-sided
p <= 3.5e-4 (the Bap1 value). Also, without flank matching, all 766 lower-count loci."""
import numpy as np, pandas as pd, time
from scipy.stats import fisher_exact
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
d = pd.read_csv("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/atac_null.tsv", sep="\t")
w = d.pivot_table(index="locus", columns="library", values=["core", "flankB"], aggfunc="sum")
mts = [f"ATAC_mut{i}" for i in range(2, 7)]
m1c, m1f = w["core"]["ATAC_mut1"].to_numpy(), w["flankB"]["ATAC_mut1"].to_numpy()
rc, rf = w["core"][mts].sum(1).to_numpy(), w["flankB"][mts].sum(1).to_numpy()
rng = np.random.default_rng(7)
for label, k in [("flank-matched (mut1 fB 150-300, ref fB 300-560)", (m1f >= 150) & (m1f <= 300) & (rf >= 300) & (rf <= 560)),
                 ("all loci with ref core>=20 before thinning", rc >= 20)]:
    idx = np.where(k)[0]
    ge, pv, n = 0, 0, 0
    for rep in range(200):
        a = rng.binomial(m1c[idx], 0.19); c = rng.binomial(rc[idx], 0.19)
        for ai, bi, ci, di in zip(a, m1f[idx], c, rf[idx]):
            n += 1
            orr = ((ai + 0.5) / (bi + 0.5)) / ((ci + 0.5) / (di + 0.5))
            ge += orr >= 3.08
        if rep < 20:
            for ai, bi, ci, di in zip(a, m1f[idx], c, rf[idx]):
                pv += fisher_exact([[ai, bi], [ci, di]], alternative="greater")[1] <= 3.5e-4
    print(f"{label}: loci {len(idx)}, simulated tables {n}; frac OR>=3.08 {ge/n:.4f}; frac one-sided Fisher p<=3.5e-4 (first 20 reps) {pv/(len(idx)*20):.4f}")
    print(f"   median thinned mut1 core {np.median(rng.binomial(m1c[idx],0.19)):.0f}, ref core {np.median(rng.binomial(rc[idx],0.19)):.0f}, mut1 fB {np.median(m1f[idx]):.0f}, ref fB {np.median(rf[idx]):.0f}")
