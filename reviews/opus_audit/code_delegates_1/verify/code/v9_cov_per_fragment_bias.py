# research/reviews/opus_audit/code_delegates_1/verify/code/v9_cov_per_fragment_bias.py
"""Verifier step V9: per-date mut/ctrl log2 ratio of readable coverage per unique fragment (F1 key number),
from my own V1 statistics (computed from the parquets). Per date: mean log2 over mutants minus mean over
controls. Also the same for mean fragment span."""
import numpy as np, pandas as pd
r = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv", sep="\t")
r["mut"] = r.public_name.str.contains("Mut")
rows = []
for d, g in r.groupby("collection_date"):
    row = {"date": d}
    for col in ["cov_readable_per_frag", "cov_all_per_frag", "mean_span"]:
        row[col] = np.log2(g[g.mut][col]).mean() - np.log2(g[~g.mut][col]).mean()
    rows.append(row)
o = pd.DataFrame(rows); o.loc[len(o)] = {"date": "mean", **o.drop(columns="date").mean().to_dict()}
o.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v9_cov_per_fragment_bias.tsv", sep="\t", index=False)
print(o.round(4).to_string(index=False))
print("range of readable coverage per fragment:", r.cov_readable_per_frag.min().round(3), r.cov_readable_per_frag.max().round(3))
