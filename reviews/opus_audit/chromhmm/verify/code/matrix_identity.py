# research/reviews/opus_audit/chromhmm/verify/code/matrix_identity.py
"""Are the 'addison_' (Jan 8 2026, 4v4) and 'Bullarda__' (Jan 12 2026, 6v6) state-3 H2AK119ub matrices built
from the same libraries? Per-row (segment) mean per sample in each matrix; Spearman correlation of every addison
sample with every Bullarda sample across the 11,901 rows, plus the median per-row ratio (a pure rescaling of the
same coverage gives correlation ~1 and a constant ratio)."""
import gzip
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def row_means(path):
    with gzip.open(path, "rt") as fh:
        hdr = json.loads(fh.readline()[1:])
    bnd, labs = hdr["sample_boundaries"], hdr["sample_labels"]
    out = []
    for ch in pd.read_csv(path, sep="\t", header=None, skiprows=1, chunksize=2000,
                          usecols=list(range(6, 6 + bnd[-1])), dtype=np.float64, compression="gzip"):
        a = ch.to_numpy()
        out.append(np.column_stack([np.nanmean(a[:, bnd[i]:bnd[i + 1]], axis=1) for i in range(len(labs))]))
    return pd.DataFrame(np.vstack(out), columns=labs)


a = row_means(sys.argv[1])
b = row_means(sys.argv[2])
rows = []
for x in a.columns:
    for y in b.columns:
        rho = spearmanr(a[x], b[y]).correlation
        ok = (a[x] > 0) & (b[y] > 0)
        rows.append(dict(addison=x, bullarda=y, spearman=rho, median_ratio=float(np.median(a[x][ok] / b[y][ok]))))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[3], sep="\t", index=False, float_format="%.4f")
best = R.loc[R.groupby("addison").spearman.idxmax()]
print(best.to_string(index=False))
same = R[R.addison == R.bullarda]
print(same.to_string(index=False))
