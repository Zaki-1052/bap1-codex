# research/reviews/opus_audit/code_main/code/compare_matched.py
"""Compare compartment-matched contrasts from the original half-pair fragments with the corrected full-pair run."""
import pandas as pd
a = pd.read_csv("/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv", sep="\t")
b = pd.read_csv("results/matched_contrasts_fixedfrag.tsv", sep="\t")
m = a.merge(b, on=["focal", "pc", "mark", "age"], suffixes=("_orig", "_fixed"))
m["delta_mean"] = m.mean_fixed - m.mean_orig
cols = ["focal", "pc", "mark", "age", "mean_orig", "mean_fixed", "delta_mean", "min_orig", "max_orig", "min_fixed", "max_fixed", "n_neg_orig", "n_neg_fixed", "n_units_fixed"]
m = m[cols]
m.to_csv("results/matched_contrasts_compare.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
sel = m[m.mark.isin(["ring1b", "me3", "ub", "ac"])]
print(sel[sel.focal.isin(["me3_only", "active"])].round(3).to_string(index=False))
print("max |delta| adult ub/ac (unchanged inputs):", round(m[(m.age == "adult") & m.mark.isin(["ub", "ac"])].delta_mean.abs().max(), 6))
print("max |delta| P12 and RING1B:", round(m[(m.age == "P12") | (m.mark == "ring1b")].delta_mean.abs().max(), 4))
