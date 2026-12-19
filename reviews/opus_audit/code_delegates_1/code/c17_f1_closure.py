# research/reviews/opus_audit/code_delegates_1/code/c17_f1_closure.py
"""Audit check C17 (closure for F1): if the depth scale were a share scale, then per date
[ratio of sums on the lab (rnorm) scale] - [ratio of sums on the depth scale] would equal the lab offset
(log2 total readable rnorm signal mut/ctrl; lab_trace/results/offset_summary.tsv). Compare the residual for the
original fragment-count scale and the corrected readable-coverage-share scale, for every region set."""
import numpy as np, pandas as pd
LT = "/data2/codex/research/investigations/ub_composition/lab_trace/results"
orig = pd.read_csv(f"{LT}/region_stats.tsv", sep="\t")
corr = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c2_region_stats_share.tsv", sep="\t")
off = pd.read_csv(f"{LT}/offset_summary.tsv", sep="\t").set_index("date").lab_offset_log2_total_rnorm.iloc[:4].to_numpy()
rows = []
for s in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
    rn = np.array([float(x) for x in orig[(orig.set == s) & (orig.scale == "rnorm")].ratio_of_sums_per_date.iloc[0].split(";")])
    for frag, oname in [("all", "depth_all"), ("q30u", "depth_q30u")]:
        o = np.array([float(x) for x in orig[(orig.set == s) & (orig.scale == oname)].ratio_of_sums_per_date.iloc[0].split(";")])
        c = np.array([float(x) for x in corr[(corr.set == s) & (corr.frag == frag) & corr.scale.str.startswith("readable")].per_date.iloc[0].split(";")])
        rows.append(dict(set=s, frag=frag, resid_original=";".join(f"{v:+.3f}" for v in (rn - o) - off),
                         resid_corrected=";".join(f"{v:+.3f}" for v in (rn - c) - off),
                         max_abs_original=float(np.abs((rn - o) - off).max()), max_abs_corrected=float(np.abs((rn - c) - off).max())))
r = pd.DataFrame(rows)
print("lab offset per date:", np.round(off, 3))
print(r.round(3).to_string(index=False))
r.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c17_f1_closure.tsv", sep="\t", index=False)
