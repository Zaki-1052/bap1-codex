# research/reviews/opus_audit/code_delegates_1/verify/code/v10_closure.py
"""Verifier step V10 (F1 closure, key number): divide the delegate's q30u fragment-coverage region sums by
MY readable coverage totals (V1, from the parquets) and by fragment counts, then per date compute
  residual = ROS(rnorm) - ROS(coverage scale) - lab offset (offset_summary.tsv, observed track totals).
If the coverage-share scale is the one that differs from the lab scale only by the common offset, the
share residuals should be ~0 and the per-fragment residuals should equal minus the coverage-per-fragment bias.
Only the delegate's region sums (raw coverage sums, not their normalization) are reused."""
import numpy as np, pandas as pd
LT = "/data2/codex/research/investigations/ub_composition/lab_trace/results"
V = "/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results"
lib = pd.read_csv(f"{V}/v1_library_stats.tsv", sep="\t")
lib["lib"] = lib.public_name.str.replace("H2AK119ubLate", "", regex=False)
lib = lib.set_index("lib")
off = pd.read_csv(f"{LT}/offset_summary.tsv", sep="\t").set_index("date").iloc[:, 0]
rows = []
for st in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
    cov = pd.read_csv(f"{LT}/region_sums_{st}_frag_q30u.tsv.gz", sep="\t").drop_duplicates(["chrom", "start", "end"])
    rn = pd.read_csv(f"{LT}/region_sums_{st}_rnorm.tsv.gz", sep="\t").drop_duplicates(["chrom", "start", "end"])
    assert (cov[["chrom", "start", "end"]].to_numpy() == rn[["chrom", "start", "end"]].to_numpy()).all()
    L = lib.index.tolist()
    s_cov, s_rn = cov[L].sum(), rn[L].sum()
    share = s_cov / lib.loc[L, "cov_readable_total"]
    perfrag = s_cov / lib.loc[L, "n_unique"]
    for d, g in lib.groupby("collection_date"):
        mu = [l for l in g.index if l.startswith("Mut")]; ct = [l for l in g.index if l.startswith("Ctrl")]
        f = lambda s: np.log2(s[mu]).mean() - np.log2(s[ct]).mean()
        rows.append({"set": st, "date": d, "ros_rnorm": f(s_rn), "ros_share": f(share), "ros_perfrag": f(perfrag),
                     "offset": off.loc[d], "resid_share": f(s_rn) - f(share) - off.loc[d],
                     "resid_perfrag": f(s_rn) - f(perfrag) - off.loc[d]})
o = pd.DataFrame(rows)
o.to_csv(f"{V}/v10_closure.tsv", sep="\t", index=False)
print(o.round(3).to_string(index=False))
print(o.groupby("set")[["ros_share", "ros_perfrag"]].mean().round(3).to_string())
print("max |resid| share", o.resid_share.abs().max().round(3), "; per fragment", o.resid_perfrag.abs().max().round(3))
