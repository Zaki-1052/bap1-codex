# research/investigations/ub_composition/sensitivity/code/over50.py
"""Aggregated >50 kb row for task (g): distance classes 50-100, 100-200, 200-500 and >500 kb summed.

Run from this directory: python over50.py  (reads ../results/counts, writes ../results/distance_over50kb_aggregate.tsv)
"""
import pandas as pd

from summarize_variants import load, decode_main, effects

cnt, rec, terr, meta = load("../results/counts")
m = decode_main(cnt[(cnt.mapping == "lab") & (cnt.variant == "q30_dedup") & (cnt.scheme == "main")])
tot = m[m.lab != 7].groupby("srr")["count"].sum()
rows = []
for ex, fe in [("all_readable", lambda d: d.lab != 7),
               ("quiet_only_no_diffbind", lambda d: d.lab.isin([0, 1]) & (d.ovl == 0))]:
    for gs, fg in [("intergenic", lambda d: d.tierN == 0), ("genic", lambda d: d.tierN > 0)]:
        sub = m[fe(m) & fg(m) & (m.dac >= 8)]
        sh = (sub.groupby("srr")["count"].sum() / tot).to_frame(">50kb_aggregate")
        v = effects(sh, meta)[">50kb_aggregate"]
        rows.append({"exclusion": ex, "gene_set": gs, "distance": ">50kb_aggregate", "mean_over_dates": v.mean(),
                     "per_date": ",".join(f"{x:+.3f}" for x in v), "n_dates_negative": int((v < 0).sum())})
out = pd.DataFrame(rows)
out.to_csv("../results/distance_over50kb_aggregate.tsv", sep="\t", index=False)
print(out.round(3).to_string())
