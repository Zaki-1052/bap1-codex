# research/reviews/opus_audit/upstream/code/small_summaries.py
"""Small summaries cited in README: (a) max |opus - full_fwd1| class effect (isolates MAPQ/span rule differences
from the half-pair loss), (b) lab-index fragments falling in lab-unreadable bins, (c) RING1B unique fractions by pair,
(d) Cre-region territory by class."""
from pathlib import Path
import numpy as np
import pandas as pd
R = Path(__file__).resolve().parents[1] / "results"
e = pd.read_csv(R / "fragment_parity_effects.tsv", sep="\t")
e = e[e.unit == "mean"]
cols = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "quiet", "me3_only_minus_quiet"]
for mark in e.mark.unique():
    a = e[(e.mark == mark) & (e.version == "opus")][cols].to_numpy()
    b = e[(e.mark == mark) & (e.version == "full_fwd1")][cols].to_numpy()
    c = e[(e.mark == mark) & (e.version == "full")][cols].to_numpy()
    print(mark, "max|opus-full_fwd1|", round(float(np.abs(a - b).max()), 4), "max|full_fwd1-full|", round(float(np.abs(b - c).max()), 4))
m = pd.read_csv(R / "mask_genotype.tsv", sep="\t")
print("lab_index frac of unique q30 fragments in lab-unreadable bins: min", round(m[m.reference == "lab_index"].frac_in_lab_unreadable.min(), 5),
      "max", round(m[m.reference == "lab_index"].frac_in_lab_unreadable.max(), 5))
L = pd.read_csv(R / "ring1b_dedup_libraries.tsv", sep="\t")
print(L[L.version == "full_dedup"].pivot_table(index="unit", columns="genotype", values="unique_frac").round(3))
t = pd.read_csv(R / "cre_territory_H2AK119ubLate.tsv", sep="\t", header=None, index_col=0)[1]
t = t[t.index.str.startswith("cre_")]
print((t[t > 0] / 1e6).round(4).to_string())
