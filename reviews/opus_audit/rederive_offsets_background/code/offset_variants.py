# research/reviews/opus_audit/rederive_offsets_background/code/offset_variants.py
"""Date-paired offsets (ratio of summed totals within date, mean over dates) under each
bin-set variant, using the verified track-to-date mapping from track_totals_annotated.tsv."""
import sys, time
import numpy as np, pandas as pd
a = pd.read_csv("results/track_totals_annotated.tsv", sep="\t")
v = pd.read_csv("results/lab_binset_totals.tsv", sep="\t")
d = a.merge(v, on=["mark", "cond", "rep"])
rows = []
for col in ["total_readable", "auto_all", "autoX_all", "autoX_minus_mask"]:
    for mark, g in d.groupby("mark"):
        per = {}
        for date, h in g.groupby("date"):
            per[date] = np.log2(h[h.cond == "mut"][col].sum() / h[h.cond == "ctrl"][col].sum())
        rows.append(dict(variant=col, mark=mark, **{k: round(x, 4) for k, x in per.items()}, mean=round(np.mean(list(per.values())), 4),
                         pooled=round(np.log2(g[g.cond == "mut"][col].mean() / g[g.cond == "ctrl"][col].mean()), 4)))
out = pd.DataFrame(rows)
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
pd.set_option("display.width", 250)
print(out.to_string())
out.to_csv("results/offset_variants.tsv", sep="\t", index=False)
