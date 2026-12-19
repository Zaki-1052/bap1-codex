# research/reviews/opus_audit/code_delegates_2/code/ring1b_by_deletion.py
"""RING1B pair effects (independent recount) split by Bap1 deletion status of the mutant library.
Deletion status from reviews/opus_audit/settle_ctrl3 (floxed-exon retention): pairs 260810_p3 and 260430_p4 have a
detectable deletion in the mutant; 260810_p1 and 260810_p2 do not. Input: results/recount_pair_effects.tsv."""
import pandas as pd
P = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/results/recount_pair_effects.tsv", sep="\t")
P = P[P.assay == "RING1B_adult"].copy()
P["mutant_deleted"] = P.pair.isin(["260810_p3", "260430_p4"])
cols = ["R_quiet", "raw::quiet", "raw::me3_only", "raw::hox", "raw::ov_up", "raw::ov_down",
        "adj::me3_only", "adj::hox", "adj::ov_up", "adj::ov_down", "adj::bivalent__down", "adj::me3_only__up"]
out = P[["pair", "mutant_deleted"] + cols]
out.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/results/ring1b_by_deletion.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250)
print(out.round(3).to_string(index=False))
print(out.groupby("mutant_deleted")[cols].mean().round(3).T.to_string())
