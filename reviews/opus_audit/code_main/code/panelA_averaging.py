# research/reviews/opus_audit/code_main/code/panelA_averaging.py
"""verify_lab_scale.py (panel A) mixes two averages within a date: lab_scale = log2(mean mut / mean ctrl)
of class totals, share_scale = mean log2 mut share - mean log2 ctrl share. Quantify how much the claim
'lab scale = depth scale + one constant per date' is affected by that mix, using the original class sums."""
import numpy as np, pandas as pd
D = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/lab_scale_class_sums.tsv", sep="\t", dtype={"date": str})
rows = []
for d, s in D.groupby("date"):
    m, c = s[s.genotype == "Mut"], s[s.genotype == "Ctrl"]
    off = np.log2(m.readable.mean() / c.readable.mean())
    for k in ["me3_only", "quiet", "quiet_inter", "quiet_genic", "active", "flank", "ub_other"]:
        lab = np.log2(m[k].mean() / c[k].mean())
        sh_meanlog = np.log2(m[k] / m.readable).mean() - np.log2(c[k] / c.readable).mean()
        sh_logmean = np.log2((m[k] / m.readable).mean() / (c[k] / c.readable).mean())
        rows.append({"date": d, "class": k, "lab_scale": lab, "offset_readable": off, "share_meanlog": sh_meanlog,
                     "share_logmean": sh_logmean, "lab_minus_offset_minus_share_meanlog": lab - off - sh_meanlog,
                     "lab_minus_offset_minus_share_logmean": lab - off - sh_logmean})
R = pd.DataFrame(rows)
R.to_csv("results/panelA_averaging.tsv", sep="\t", index=False)
print(R.round(4).to_string(index=False))
print("max |lab - offset - share_meanlog| =", round(R.lab_minus_offset_minus_share_meanlog.abs().max(), 4))
print("class means over dates, share_meanlog vs share_logmean:")
print(R.groupby("class")[["share_meanlog", "share_logmean", "lab_scale"]].mean().round(4).to_string())
