# research/reviews/opus_audit/offset_marks/verify/code/estimator_check.py
"""Why does OPUS_REPORT line 109 (from lab_trace/results/offset_summary.tsv) give -0.170 for H2AK119ub 2024-07-25
while p99_other_marks and this verification give -0.172? Compare two per-date estimators on the verification totals:
log2(mean mut / mean ctrl) versus the mean over replicate-numbered pairs of log2(mut_i / ctrl_i)."""
import numpy as np, pandas as pd
for s, col in [("adult_ub", "T_opusbins64"), ("adult_ac", "T_opusbins64"), ("adult_me3", "T_opusbins64")]:
    D = pd.read_csv(f"results/totals_{s}.tsv", sep="\t", dtype=str)
    D[col] = D[col].astype(float)
    bcol = "batch_alt" if s == "adult_me3" else "batch"  # me3: dates after the 1<->2 correction
    D["rep"] = D.track.str.extract(r"(\d+)\.bw$")[0].astype(int)
    for b, g in D.groupby(bcol):
        c, m = g[g.genotype == "ctrl"].sort_values("rep"), g[g.genotype == "mut"].sort_values("rep")
        lom = np.log2(m[col].mean() / c[col].mean())
        mol = np.mean(np.log2(m[col].values / c[col].values))
        print(s, b, f"n={len(c)}v{len(m)}", f"log2_of_means={lom:+.4f}", f"mean_of_paired_log2={mol:+.4f}")
