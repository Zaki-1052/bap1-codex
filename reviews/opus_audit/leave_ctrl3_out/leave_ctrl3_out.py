# research/reviews/opus_audit/leave_ctrl3_out/leave_ctrl3_out.py
"""Sensitivity of the O1 H2AK119ub class effects to H2AK119ubLateCtrl3, the Cre-positive, Bap1-intact
control (PI note). Same estimator as investigations/ub_composition/code/summarize.py: shares of readable
unique fragments, mean log2 share by genotype within date, mutant minus control, then mean over dates.
On 2024-07-25 the control side becomes Ctrl4 alone."""
from pathlib import Path
import numpy as np, pandas as pd
IN = Path("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv")
CL = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["ov_up", "ov_down"]
df = pd.read_csv(IN, sep="\t", dtype={"date": str})
def effects(d):
    readable = d[[f"n_{c}" for c in CL]].sum(axis=1)
    s = d[["date", "genotype", "public_name"]].copy()
    for c in CL + OV:
        s[c] = d[f"n_{c}"] / readable
    s["quiet"] = (d["n_quiet_inter"] + d["n_quiet_genic"]) / readable
    rows = []
    for date, sub in s.groupby("date"):
        r = {"date": date}
        for c in CL + OV + ["quiet"]:
            r[c] = np.log2(sub.loc[sub.genotype == "mut", c]).mean() - np.log2(sub.loc[sub.genotype == "ctrl", c]).mean()
        r["me3_minus_quiet"] = r["me3_only"] - r["quiet"]
        rows.append(r)
    e = pd.DataFrame(rows)
    return e, e.drop(columns="date").mean()
all_e, all_m = effects(df)
lo_e, lo_m = effects(df[df.public_name != "H2AK119ubLateCtrl3"])
out = pd.DataFrame({"all_libraries": all_m, "without_Ctrl3": lo_m, "difference": lo_m - all_m}).round(4)
out.to_csv("leave_ctrl3_out.tsv", sep="\t")
print(out.to_string())
print("\n2024-07-25 date, all vs without Ctrl3:")
print(pd.concat([all_e[all_e.date == "2024-07-25"], lo_e[lo_e.date == "2024-07-25"]]).round(3).to_string(index=False))
