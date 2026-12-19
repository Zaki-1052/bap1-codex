# research/reviews/opus_audit/astra_unreviewed/verify/code/v_inside_genes_pergene.py
"""Quick alternative-route check of inside_genes +0.180 share (and total -0.042, 5hmCG +0.082):
weight-averaged per-gene adult (high - low) contrasts from the study's primary_per_gene.tsv.gz,
with a delete-one-autosome jackknife (t, 18 df). The auditor used dna.parquet and assignment weights."""
import numpy as np, pandas as pd
from scipy import stats
p = pd.read_csv("/data2/codex/research/investigations/inside_genes/results/primary_per_gene.tsv.gz", sep="\t")
w = p.high.values
rows = []
for f in ["T", "M", "H", "share"]:
    x = p[f"adult_{f}"].values
    est = np.sum(w * x) / w.sum()
    chs = sorted(p.chrom.unique()); loo = []
    for c in chs:
        k = p.chrom.values != c; loo.append(np.sum(w[k] * x[k]) / w[k].sum())
    loo = np.array(loo); se = np.sqrt((len(loo) - 1) / len(loo) * ((loo - loo.mean()) ** 2).sum()); q = stats.t.ppf(.975, len(chs) - 1)
    rows.append(dict(form=f, genes=len(p), estimate=est, lo=est - q * se, hi=est + q * se, n_pos=int((x > 0).sum()), n_neg=int((x < 0).sum())))
res = pd.DataFrame(rows); print(res.round(4).to_string())
res.to_csv("/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results/inside_genes_pergene.tsv", sep="\t", index=False)
