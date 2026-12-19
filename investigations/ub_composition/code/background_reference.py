# research/investigations/ub_composition/code/background_reference.py
"""Checks on background models (Fable consultation 8). Treat unmarked-chromatin reads as pure background
with fraction b_g = s_quiet / t_quiet per genotype; domain signal per background read = (s_me3 - b*t_me3)/b.
General form: log2 change = log2[(s_m - b_m t)/(s_c - b_c t)] + log2(b_c/b_m)."""
import numpy as np, pandas as pd
T = pd.read_csv("results/igg_class_shares.tsv", sep="\t", index_col=0)
S = pd.read_csv("results/igg_background_sweep.tsv", sep="\t")
out = {}
for g in ["ctrl", "mut"]:
    b = T.loc["quiet", f"ub_{g}"] / T.loc["quiet", "territory"]
    out[g] = {"b_pure_background": b, "domain_signal_per_background_read": (T.loc["me3_only", f"ub_{g}"] - b * T.loc["me3_only", "territory"]) / b}
O = pd.DataFrame(out).T; print(O.round(4).to_string())
print("log2 mut/ctrl domain signal per background read:", round(np.log2(O.loc["mut", "domain_signal_per_background_read"] / O.loc["ctrl", "domain_signal_per_background_read"]), 4))
print("check 3, quiet fall >= domain fall at every b in the equal-fraction sweep:", bool((S.quiet <= S.me3_only + 1e-9).all()), "| first row:", S.iloc[0][["b", "me3_only", "quiet"]].round(3).to_dict())
O.to_csv("results/background_reference.tsv", sep="\t")
