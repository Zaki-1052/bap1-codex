# research/reviews/opus_audit/gst_scale/verify/code/v_genebody_perm_strat.py
"""Batch-stratified label permutation for the depth-scale gene-body contrast (GS1), all three adult batches.
Assignments: 252 (250917, 5 of 10) x 6 (250724, 2 of 4) x 2 (260404, 1 of 2) = 3,024.
Statistics per assignment:
  S_mean = mean of the three within-batch medians (gene-wise log2 mean-share ratio, median over genes)
  S_pool = median over genes of log2(mean share of 8 'mut' / mean share of 8 'ctrl') (the 8 v 8 pooled form)
Input: scratch bedcov/total files. Output: verify/results/v_genebody_perm_strat.tsv
"""
from pathlib import Path
from itertools import combinations, product
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"]
blocks = {}
for batch in ("250917", "250724", "260404"):
    s = ad[ad.batch == batch]
    tr = list(s.track)
    M = []
    for t in tr:
        b = pd.read_csv(SCR / f"bedcov_{t}.tsv", sep="\t", header=None)
        tot = float(pd.read_csv(SCR / f"total_{t}.tsv", sep="\t", header=None)[1].iloc[0])
        M.append(b[b.columns[-1]].to_numpy(float) / tot)
    M = np.vstack(M)
    k = int((s.genotype == "mut").sum())
    obs = tuple(i for i, t in enumerate(tr) if t in set(s[s.genotype == "mut"].track))
    blocks[batch] = (M, list(combinations(range(len(tr)), k)), obs)


def med_ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.log2(b / a)
    return float(np.median(r[np.isfinite(r)]))


# precompute per-batch medians and per-batch group means for each assignment
pre = {}
for batch, (M, combs, obs) in blocks.items():
    lst = []
    for c in combs:
        sel = np.zeros(M.shape[0], bool); sel[list(c)] = True
        lst.append((c, med_ratio(M[~sel].mean(0), M[sel].mean(0)), M[~sel], M[sel]))
    pre[batch] = lst
rows = []
for (a, b, c) in product(pre["250917"], pre["250724"], pre["260404"]):
    s_mean = (a[1] + b[1] + c[1]) / 3
    ctrl = np.vstack([a[2], b[2], c[2]]).mean(0); mut = np.vstack([a[3], b[3], c[3]]).mean(0)
    rows.append(dict(is_observed=(a[0] == blocks["250917"][2] and b[0] == blocks["250724"][2] and c[0] == blocks["260404"][2]),
                     S_mean=s_mean, S_pool=med_ratio(ctrl, mut)))
R = pd.DataFrame(rows)
o = R[R.is_observed].iloc[0]
summ = []
for col in ("S_mean", "S_pool"):
    summ.append(dict(statistic=col, n_assignments=len(R), observed=o[col],
                     p_one_sided=float((R[col] <= o[col] + 1e-12).mean()),
                     p_two_sided=float((R[col].abs() >= abs(o[col]) - 1e-12).mean()),
                     perm_q025=R[col].quantile(0.025), perm_q975=R[col].quantile(0.975)))
S = pd.DataFrame(summ)
S.to_csv(OUT / "v_genebody_perm_strat.tsv", sep="\t", index=False)
print(S.round(4).to_string())
