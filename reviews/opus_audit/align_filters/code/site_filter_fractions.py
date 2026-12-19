# research/reviews/opus_audit/align_filters/code/site_filter_fractions.py
"""Per-site fraction of fragments removed by MAPQ<10, MAPQ<15 and duplicate collapsing, pooled by
genotype, from diffbind_counts.py matrices; and how many sites/calls are dominated by removed reads.
Usage: python site_filter_fractions.py PREFIX LIBTABLE LABELS_TSV OUT_TSV
  LABELS_TSV: site, call (up/down/ns) from the lab table, matched by coordinates beforehand
"""
import sys
import numpy as np
import pandas as pd

prefix, libtable, labels, out = sys.argv[1:5]
libs = pd.read_csv(libtable, sep="\t")
lab = pd.read_csv(labels, sep="\t")
C = {s: pd.read_csv(f"{prefix}_counts_{s}.tsv.gz", sep="\t").set_index("site") for s in ["Q0", "Q10", "Q15", "Q0D", "Q15D"]}
rows = []
for gt in ["ctrl", "mut"]:
    cols = libs[libs.condition == gt].column.tolist()
    t = {s: C[s][cols].sum(axis=1) for s in C}
    df = pd.DataFrame({"site": C["Q0"].index, "genotype": gt,
                       "n_Q0": t["Q0"].values,
                       "frac_lt10": (1 - t["Q10"] / t["Q0"].replace(0, np.nan)).values,
                       "frac_lt15": (1 - t["Q15"] / t["Q0"].replace(0, np.nan)).values,
                       "frac_dup": (1 - t["Q0D"] / t["Q0"].replace(0, np.nan)).values})
    rows.append(df)
d = pd.concat(rows).merge(lab, on="site")
d.to_csv(out, sep="\t", index=False)
w = d.pivot_table(index=["site", "call"], columns="genotype", values=["frac_lt10", "frac_dup"]).reset_index()
print("sites:", len(w))
for call, g in w.groupby("call"):
    print(f"{call:8s} n={len(g):6d}  median frac MAPQ<10 ctrl {g[('frac_lt10','ctrl')].median():.3f} mut {g[('frac_lt10','mut')].median():.3f}; "
          f">50% MAPQ<10 (either genotype) {int(((g[('frac_lt10','ctrl')] > 0.5) | (g[('frac_lt10','mut')] > 0.5)).sum())}; "
          f"median dup ctrl {g[('frac_dup','ctrl')].median():.3f} mut {g[('frac_dup','mut')].median():.3f}; >50% dup {int(((g[('frac_dup','ctrl')] > 0.5) | (g[('frac_dup','mut')] > 0.5)).sum())}")
