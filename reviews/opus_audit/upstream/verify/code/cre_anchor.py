# research/reviews/opus_audit/upstream/verify/code/cre_anchor.py
"""Compare my 'withcre' recompute with the archived O1 date_effects.tsv and O3 summary.tsv (quiet >500kb, ub)."""
import pandas as pd
mine = pd.read_csv("results/cre_date_effects.tsv", sep="\t", dtype={"date": str})
mine = mine[mine["mode"] == "withcre"].set_index("date")
arch = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/date_effects.tsv", sep="\t", dtype={"date": str})
arch = arch[arch.mark == "H2AK119ubLate"].set_index("date")
cols = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "quiet"]
d = (mine[cols] - arch.loc[mine.index, cols]).abs()
print("max |mine - archived O1 date effects| over 4 dates x 8 classes:", float(d.to_numpy().max()))
print("archived mean me3_only - quiet:", float((arch.me3_only - arch.quiet).mean()))
s = pd.read_csv("/data2/codex/research/investigations/ub_composition/compartment/summary.tsv", sep="\t")
row = s[(s.table == "quiet_by_dist") & (s.mark == "ub") & (s.dist == ">500kb")]
print(row.to_string(index=False))
print("my withcre quiet_far mean:", float(mine.quiet_far.mean()))
