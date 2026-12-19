# research/reviews/opus_audit/code_delegates_1/code/c11_offset_prediction.py
"""Audit check C11 (lab_trace README bottom line 2 / offset_summary.tsv): the 'lab rule on depth-normalized
fragment coverage' divides each library's 99th-percentile bin coverage by its fragment COUNT. The offset it is
meant to predict is log2(total readable signal mut/ctrl) after equalizing z99, i.e. minus the log2 ratio of
z99 / readable total. Recompute the prediction with z99 divided by each library's readable coverage total
(the share scale) and compare per date with the observed track offset."""
import numpy as np, pandas as pd
LT = "/data2/codex/research/investigations/ub_composition/lab_trace/results"
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
q = pd.read_csv(f"{LT}/quantiles.tsv", sep="\t")
cs = pd.read_csv(f"{LT}/class_sums.tsv", sep="\t")
f = pd.read_csv(f"{LT}/factors.tsv", sep="\t", index_col=0)
obs = pd.read_csv(f"{LT}/offset_summary.tsv", sep="\t").set_index("date")
cnt = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv", sep="\t")
cnt["lib"] = cnt.public_name.str.replace("H2AK119ubLate", "", regex=False); cnt = cnt.set_index("lib")
rows = []
for t, n in [("frag_all", "n_all"), ("frag_q30u", "n_unique")]:
    z = q[q.type == t].set_index("lib").z99
    tot = cs[cs.type == t].set_index("lib")[READABLE].sum(axis=1)
    for dt, g in f.groupby("date"):
        mu = [l for l in g.index if l.startswith("Mut")]; ct = [l for l in g.index if l.startswith("Ctrl")]
        per_frag = np.log2(z[mu] / cnt.loc[mu, n]).mean() - np.log2(z[ct] / cnt.loc[ct, n]).mean()
        per_share = np.log2(z[mu] / tot[mu]).mean() - np.log2(z[ct] / tot[ct]).mean()
        rows.append(dict(type=t, date=dt, observed_offset=obs.loc[dt, "lab_offset_log2_total_rnorm"],
                         predicted_original_per_fragment=-per_frag, predicted_share_scale=-per_share))
r = pd.DataFrame(rows)
r["resid_original"] = r.observed_offset - r.predicted_original_per_fragment
r["resid_share"] = r.observed_offset - r.predicted_share_scale
print(r.round(3).to_string(index=False))
print(r.groupby("type")[["observed_offset", "predicted_original_per_fragment", "predicted_share_scale"]].mean().round(3).to_string())
print("RMS residual original vs share:", r.groupby("type").apply(lambda x: pd.Series({"orig": np.sqrt((x.resid_original ** 2).mean()), "share": np.sqrt((x.resid_share ** 2).mean())})).round(3).to_string())
r.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c11_offset_prediction.tsv", sep="\t", index=False)
