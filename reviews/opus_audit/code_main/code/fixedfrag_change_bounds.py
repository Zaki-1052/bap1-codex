# research/reviews/opus_audit/code_main/code/fixedfrag_change_bounds.py
"""Bounds on how much the corrected (full-pair) P12/RING1B fragments move every temporal_order and
compartment-matched quantity, not only the quoted canonical numbers."""
import pandas as pd
R = "/data2/codex/research/reviews/opus_audit/code_main/results/"
m = pd.read_csv(R + "matched_contrasts_compare.tsv", sep="\t")
s = m[(m.age == "P12") | (m.mark == "ring1b")]
print("matched cells compared:", len(m), "| P12 or RING1B cells:", len(s), "| max |delta|", round(float(s.delta_mean.abs().max()), 4),
      "| n_neg changes:", int((s.n_neg_orig != s.n_neg_fixed).sum()))
k = ["ub_sel", "ac_sel", "group"]
a = pd.read_csv(R + "temporal_audit_original_counts_groups.tsv", sep="\t"); b = pd.read_csv(R + "temporal_audit_fixedfrag_groups.tsv", sep="\t")
cols = ["p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac", "ctrl_dev_ub_heldout_ctrls", "ctrl_dev_ac_heldout_ctrls", "p12_ub_ros", "p12_ac_ros"]
j = a.merge(b, on=k, suffixes=("_o", "_f"))
print("per split x group, max |change|:", {c: round(float((j[c + "_f"] - j[c + "_o"]).abs().max()), 4) for c in cols})
ga, gb = a.groupby("group")[cols].mean(), b.groupby("group")[cols].mean()
print("group means over 36 splits, original:\n", ga.round(3).to_string())
print("corrected minus original:\n", (gb - ga).round(3).to_string())
print("max |change| of group means:", round(float((gb - ga).abs().max().max()), 4))
o = pd.read_csv("/data2/codex/research/investigations/temporal_order/results/effects_by_date.tsv", sep="\t")
f = pd.read_csv(R + "effects_by_date_fixedfrag.tsv", sep="\t")
jj = o.merge(f, on=["mark", "age", "date", "group"], suffixes=("_o", "_f")); jj = jj[jj.age == "P12"].copy(); jj["d"] = jj.effect_f - jj.effect_o
print(jj[["mark", "date", "group", "effect_o", "effect_f", "d"]].round(3).to_string(index=False))
print("P12 per-date sign changes:", int(((jj.effect_o > 0) != (jj.effect_f > 0)).sum()), "of", len(jj))
