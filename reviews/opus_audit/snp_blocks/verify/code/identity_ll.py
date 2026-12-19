# research/reviews/opus_audit/snp_blocks/verify/code/identity_ll.py
"""Identity test for the auditor's cross-assay links of 2024-07-25 (ub subsample vs full-depth RNA) and the 2024-01-03
trios. For each pair (query Q = subsampled library, reference R = full-depth or other library), take 1 Mb windows where
R's state is confident (B6: r < 0.08; het: 0.75 <= r <= 1.3; hom: r >= 1.7; >= 150 capped reads in R) and compute the
binomial log-likelihood of Q's capped alt/total counts under p = eps (B6), 0.5*qbar (het) or qbar (hom), eps = 0.003.
Reported: LL per window relative to the best reference, and the number of windows where Q contradicts R
(Q r >= 0.4 where R is B6, or Q r < 0.15 where R is het/hom, with >= 20 capped reads in Q).
Usage: python identity_ll.py <results_dir>
"""
import sys
import numpy as np, pandas as pd
from scipy.stats import binom
R = sys.argv[1]
G = pd.read_csv(f"{R}/genome_window_calls.tsv.gz", sep="\t")
G["q"] = G.nq / G.nn
P = {l: g.set_index(["chrom", "mb"]) for l, g in G.groupby("lib")}
def state(g):
    s = pd.Series("none", index=g.index)
    ok = g.nn >= 150
    s[ok & (g.r < 0.08)] = "B6"; s[ok & (g.r >= 0.75) & (g.r <= 1.3)] = "het"; s[ok & (g.r >= 1.7)] = "hom"
    return s
queries = {"H2AK119ubLateCtrl3": "2024-07-25", "H2AK119ubLateCtrl4": "2024-07-25", "H2AK119ubLateMut3": "2024-07-25", "H2AK119ubLateMut4": "2024-07-25"}
refs = [f"RNAseqLate{g}{i}" for g in ["Ctrl", "Mut"] for i in range(1, 8)] + ["H2AK119ubLateCtrl3", "H2AK119ubLateCtrl4", "H2AK119ubLateMut3", "H2AK119ubLateMut4"]
rows = []
for q in queries:
    Q = P[q]
    for r in refs:
        if r == q: continue
        Rf = P[r]; st = state(Rf)
        idx = st.index[st != "none"].intersection(Q.index)
        if len(idx) == 0: continue
        qq = Q.loc[idx]; s = st.loc[idx]; qbar = Rf.loc[idx, "q"]
        p = np.where(s == "B6", 0.003, np.where(s == "het", 0.5 * qbar, np.minimum(qbar, 0.995)))
        a = np.round(qq.a).astype(int); n = np.round(qq.nn).astype(int)
        ll = binom.logpmf(a, n, p).sum()
        contra = int((((s == "B6") & (qq.r >= 0.4)) | ((s != "B6") & (qq.r < 0.15))).where(qq.nn >= 20, False).sum())
        nonb6 = int(((s != "B6") & (qq.nn >= 20)).sum())
        rows.append(dict(query=q, ref=r, windows=len(idx), ref_nonB6_windows_q_measured=nonb6, contradictions=contra, loglik=ll))
T = pd.DataFrame(rows)
T["delta_ll_vs_best"] = T.loglik - T.groupby("query").loglik.transform("max")
T = T.sort_values(["query", "delta_ll_vs_best"], ascending=[True, False])
T.to_csv(f"{R}/identity_ll.tsv", sep="\t", index=False, float_format="%.2f")
pd.set_option("display.width", 200)
print(T.groupby("query").head(4).to_string())
