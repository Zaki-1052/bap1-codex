# research/reviews/opus_audit/parmar_method/code/validation_sample.py
"""Draw a validation sample of regions for a computeMatrix-vs-fast_tally check.

me3late: 60 random regions; pcgenes: 40 random genes plus the 10 longest and the
10 shortest genes on chr1-19/X (seed 20261219). Writes two 3-column BEDs.
Usage: python validation_sample.py <me3late.bed> <pcgenes.bed> <outdir>
"""
import sys

import numpy as np
import pandas as pd

rng = np.random.default_rng(20261219)
me3 = pd.read_csv(sys.argv[1], sep="\t", header=None, usecols=[0, 1, 2])
gen = pd.read_csv(sys.argv[2], sep="\t", header=None, usecols=[0, 1, 2])
main = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
gen = gen[gen[0].isin(main)].copy()
gen["L"] = gen[2] - gen[1]
a = me3.iloc[np.sort(rng.choice(len(me3), 60, replace=False))]
g_rand = gen.iloc[rng.choice(len(gen), 40, replace=False)]
g_long = gen.nlargest(10, "L")
g_short = gen.nsmallest(10, "L")
g = pd.concat([g_rand, g_long, g_short]).drop_duplicates(subset=[0, 1, 2])
a.to_csv(f"{sys.argv[3]}/val_me3late.bed", sep="\t", header=False, index=False)
g[[0, 1, 2]].to_csv(f"{sys.argv[3]}/val_pcgenes.bed", sep="\t", header=False, index=False)
print(len(a), len(g), "longest", g_long["L"].max(), "shortest", g_short["L"].min())
