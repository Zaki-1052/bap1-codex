# research/investigations/ub_composition/code/hox_snr_check.py
"""Hox clusters after signal-fraction scaling: log2(R_hox / R_quiet) per pair, where R is the mutant/control
ratio of excess share over territory (other_assays/code/snr_diagnostic.py definitions)."""
import numpy as np, pandas as pd
H = pd.read_csv("other_assays/results/hox_pair_effects.tsv", sep="\t")
S = pd.read_csv("other_assays/results/snr_diagnostic.tsv", sep="\t", dtype={"unit": str})
S = S[(S.unit_type == "pair") & S.assay.str.endswith("|pairs")].copy()
S["assay2"] = S.assay.str.replace("|pairs", "", regex=False)
m = H.merge(S[["assay2", "unit", "R_quiet"]], left_on=["assay", "pair"], right_on=["assay2", "unit"], how="inner")
m["adj_hox"] = np.log2(m.R_hox / m.R_quiet)
m.to_csv("results/hox_snr_check.tsv", sep="\t", index=False)
print(m[["assay", "pair", "log2_share_ratio", "R_hox", "R_quiet", "adj_hox"]].round(3).to_string(index=False))
print(m.groupby("assay").agg(raw=("log2_share_ratio", "mean"), adj=("adj_hox", "mean"), n=("adj_hox", "size"), n_neg=("adj_hox", lambda x: int((x < 0).sum()))).round(3))
