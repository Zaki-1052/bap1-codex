# research/reviews/opus_audit/astra_unreviewed/verify/code/v_selection_vs_batch.py
"""Is the auditor's F6 gap (selecting batch -9.06 vs held-out -7.42) selection (regression to the
mean) or a batch difference? Mirror design: tiles selected with split 22 (adult batch-2 + P12
suffix-2 controls) should show the larger loss in batch 2 and the smaller in batch 1 if selection
drives it; a pure batch difference would keep batch 1 more negative in both designs."""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations"; OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"
d = pd.read_parquet(f"{R}/acquisition/results/windows.parquet")
T = pd.read_csv(f"{OUT}/tile_T_L2.tsv.gz", sep="\t").set_index("row").loc[np.arange(len(d))]
b1 = ((T.T12 - T.T8) + (T.T14 - T.T10)).values / 2
b2 = ((T.T13 - T.T9) + (T.T15 - T.T11)).values / 2
print("max |b1 - total_adult22|:", np.nanmax(np.abs(b1 - d.total_adult22.values)))
rows = []
for split, sel_b, held_b in (("11", b1, b2), ("22", b2, b1)):
    for sub, m in (("all_gain", d[f"gain{split}"].values),
                   ("gain_distal_outside_ring_dual", (d[f"gain{split}"] & d.distal & ~d.ring_tested & d.flag_both).values),
                   ("all_loss", d[f"loss{split}"].values)):
        rows.append(dict(split=split, subset=sub, n=int(m.sum()), selecting_batch=np.nanmean(sel_b[m]), held_batch=np.nanmean(held_b[m]),
                         batch1=np.nanmean(b1[m]), batch2=np.nanmean(b2[m])))
res = pd.DataFrame(rows); res["selecting_minus_held"] = res.selecting_batch - res.held_batch
res.to_csv(f"{OUT}/selection_vs_batch.tsv", sep="\t", index=False); print(res.round(3).to_string())
