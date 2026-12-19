# research/reviews/opus_audit/gst_scale/verify/code/v_genebody_perm.py
"""Label-permutation reference for the depth-scale (read share) gene-body median contrast (GS1).
Within batch 250917 (5 ctrl, 5 mut): all 252 assignments of 5 libraries to 'mut'; statistic = median over genes
of log2(mean share 'mut' / mean share 'ctrl'). Within 250724 (2 v 2): all 6 assignments. 260404 (1 v 1) has none.
Reports the observed statistic, its rank and the permutation distribution summary.
Input: scratch bedcov_<track>.tsv, total_<track>.tsv (v_bedcov.sh). Output: verify/results/v_genebody_perm.tsv
"""
from pathlib import Path
from itertools import combinations
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
rows = []
for batch in ("250917", "250724"):
    s = lib[(lib.stage == "adult") & (lib.batch == batch)]
    tr = list(s.track); mut = set(s[s.genotype == "mut"].track)
    M = []
    for t in tr:
        b = pd.read_csv(SCR / f"bedcov_{t}.tsv", sep="\t", header=None)
        tot = float(pd.read_csv(SCR / f"total_{t}.tsv", sep="\t", header=None)[1].iloc[0])
        M.append(b[b.columns[-1]].to_numpy(float) / tot)
    M = np.vstack(M)
    k = len(mut)
    stats = []
    obs = None
    for comb in combinations(range(len(tr)), k):
        sel = np.zeros(len(tr), bool); sel[list(comb)] = True
        a = M[~sel].mean(0); b = M[sel].mean(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.log2(b / a)
        st = float(np.median(r[np.isfinite(r)]))
        stats.append(st)
        if set(tr[i] for i in comb) == mut:
            obs = st
    stats = np.array(stats)
    rows.append(dict(batch=batch, n_assignments=len(stats), observed=obs,
                     n_le_observed=int((stats <= obs + 1e-12).sum()),
                     n_abs_ge_observed=int((np.abs(stats) >= abs(obs) - 1e-12).sum()),
                     perm_min=stats.min(), perm_q05=np.quantile(stats, 0.05), perm_median=np.median(stats),
                     perm_q95=np.quantile(stats, 0.95), perm_max=stats.max()))
    if batch == "250724":
        print("250724 all assignment statistics:", np.round(np.sort(stats), 4))
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_genebody_perm.tsv", sep="\t", index=False)
print(R.round(4).to_string())
