# research/reviews/opus_audit/snp_blocks/code/mixture_atacmut1.py
"""Is ATACmut1 a mixture of animals? Non-negative least squares of ATACmut1's per-window alt fraction at
shared non-B6 sites on the same quantity in every other full-depth DNA library (candidate contributors),
autosomal 1 Mb windows with >= 100 shared-site reads in ATACmut1 and every candidate. Weights estimate
the DNA share of animals whose haplotypes resemble each candidate (relatives share blocks, so a weight
identifies a haplotype pattern, not necessarily that exact animal). Same fit for every other ATAC library
as a reference for how a single-animal library decomposes.
Usage: python mixture_atacmut1.py <windows.tsv.gz> <out.tsv>
"""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import nnls

W = pd.read_csv(sys.argv[1], sep="\t")
W = W[W.chrom != "chrX"]
full = [l for l in W.lib.unique() if l.startswith(("ATAC", "Ring1B", "DevWT"))]
A = W[W.lib.isin(full)].pivot_table(index=["chrom", "mb"], columns="lib", values="shared_site_alt_frac")
N = W[W.lib.isin(full)].pivot_table(index=["chrom", "mb"], columns="lib", values="shared_site_reads")
rows = []
for target in [l for l in full if l.startswith("ATAC")]:
    cands = [l for l in full if l != target]
    ok = (N[[target] + cands] >= 100).all(axis=1)
    y = A.loc[ok, target].to_numpy()
    X = A.loc[ok, cands].to_numpy()
    w, res = nnls(X, y)
    r2 = 1 - ((y - X @ w) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    top = sorted(zip(cands, w), key=lambda t: -t[1])[:4]
    rows.append(dict(target=target, windows=int(ok.sum()), r2=r2, sum_weights=w.sum(),
                     top_weights=";".join(f"{c}:{x:.2f}" for c, x in top), n_weights_ge_0p1=int((w >= 0.1).sum())))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.3g")
pd.set_option("display.width", 250)
print(R.to_string())
