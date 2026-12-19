# research/reviews/opus_redteam/code/claim3_ac_tail.py
"""Per-date H3K27ac, H3K27me1 and H3K4me3 quiet maps at the H2AK119ub loss and gain tails, against
bins matched on MAPQ<30 fraction (the investigator's maps; quiet_bp >= 200 kb)."""
import numpy as np, pandas as pd
inv = pd.read_csv("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
inv = inv[inv.quiet_bp >= 200_000]
T = pd.read_csv("/data2/codex/research/reviews/opus_redteam/results/claim3_mb_table.tsv.gz", sep="\t", index_col=[0, 1])
ub = inv[inv.mark == "H2AK119ubLate"].pivot_table(index=["chrom", "mb"], columns="date", values="lr").dropna().mean(axis=1)
low = T.lowq_frac.reindex(ub.index)
dec = pd.qcut(low.rank(method="first"), 10, labels=False)
rows = []
for n in [20, 100]:
    for tail, ids in [("loss", ub.sort_values().index[:n]), ("gain", ub.sort_values().index[-n:])]:
        # matched comparison: same MAPQ<30 deciles, not in tail, weights by tail decile counts
        w = dec[ids].value_counts(normalize=True)
        for mark in ["H3K27acLate", "H3K27me1Late", "H3K4me3"]:
            mm = inv[inv.mark == mark].pivot_table(index=["chrom", "mb"], columns="date", values="lr").reindex(ub.index)
            for d in mm.columns:
                ref = sum(w.get(k, 0) * mm[d][(dec == k) & ~mm.index.isin(ids)].mean() for k in range(10))
                rows.append({"tail": tail, "n": n, "mark": mark, "date": d, "tail_mean": mm[d][ids].mean(), "matched_ref": ref,
                             "excess": mm[d][ids].mean() - ref, "frac_negative": (mm[d][ids] < 0).mean()})
R = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(R.round(3).to_string(index=False))
R.to_csv("/data2/codex/research/reviews/opus_redteam/results/claim3_tail_other_marks.tsv", sep="\t", index=False)
