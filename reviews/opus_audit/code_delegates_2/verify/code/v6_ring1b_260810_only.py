# research/reviews/opus_audit/code_delegates_2/verify/code/v6_ring1b_260810_only.py
"""RING1B restated on the three labelled 260810 pairs only (PI note: use 260810, ignore 260430),
from the verifier's recount (results/v2_ring1b_shares.tsv, full-pair files). Same SNR algebra as
other_assays/code/snr_diagnostic.py: adj = log2(R_c / R_quiet), R = (s_mut - t)/(s_ctrl - t); raw = log2(s_mut/s_ctrl).
Reports mean over pairs for 260810 p1-p3, for all four pairs, and for 260430 p4 alone.
"""
import numpy as np
import pandas as pd

R = "/data2/codex/research/reviews/opus_audit/code_delegates_2/verify/results/"
S = pd.read_csv(R + "v2_ring1b_shares.tsv", sep="\t", dtype={"date": str})
S = S[S.kind == "full"]
T = pd.read_csv(R + "v2_territory.tsv", sep="\t", header=None, index_col=0)[1]
cells = {"ub_up": ("s_ov_up_all", "ov_up_terr_over_readable_allbins"), "ub_down": ("s_ov_down_all", "ov_down_terr_over_readable_allbins"),
         "hox": ("s_hox", "hox"), "domains": ("s_me3_only", "me3_only")}
rows = []
for pair, g in S.groupby("pair"):
    c, m = g[g.genotype == "ctrl"].iloc[0], g[g.genotype == "mut"].iloc[0]
    rq = (m.s_quiet - T["quiet"]) / (c.s_quiet - T["quiet"])
    r = {"pair": pair, "date": c.date, "R_quiet": rq}
    for k, (col, tk) in cells.items():
        r[f"adj_{k}"] = np.log2(((m[col] - T[tk]) / (c[col] - T[tk])) / rq)
        r[f"raw_{k}"] = np.log2(m[col] / c[col])
    rows.append(r)
P = pd.DataFrame(rows)
summ = pd.DataFrame({"260810 p1-p3": P[P.date == "260810"].drop(columns=["pair", "date"]).mean(),
                     "all four pairs": P.drop(columns=["pair", "date"]).mean(),
                     "260430 p4": P[P.date == "260430"].drop(columns=["pair", "date"]).mean()}).T
P.to_csv(R + "v6_ring1b_by_pair.tsv", sep="\t", index=False, float_format="%.4f")
summ.to_csv(R + "v6_ring1b_260810_only.tsv", sep="\t", float_format="%.4f")
pd.set_option("display.width", 250)
print(P.round(3).to_string(index=False))
print(summ.round(3).to_string())
