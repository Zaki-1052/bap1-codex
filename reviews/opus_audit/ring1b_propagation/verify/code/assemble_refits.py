# research/reviews/opus_audit/ring1b_propagation/verify/code/assemble_refits.py
"""Keep only the valid count/library-size combinations from the three refit runs:
frag_all with frag_all library totals, frag_dedup with frag_dedup library totals, RLE from any run
(identical across runs), plus the mapped-reads library-size run for frag_all as a sensitivity."""
import pandas as pd
R = "/data2/codex/research/reviews/opus_audit/ring1b_propagation/verify/results/"
a = pd.read_csv(R + "refit_check_libsize_all.tsv", sep="\t"); a = a[a.counts == "frag_all"]
d = pd.read_csv(R + "refit_check_libsize_dedup.tsv", sep="\t"); d = d[d.counts == "frag_dedup"]
m = pd.read_csv(R + "refit_check.tsv", sep="\t"); m = m[(m.counts == "frag_all") & (m.norm == "lib")].assign(norm="lib_mapped_reads")
o = pd.concat([a, d, m]); o = o.drop(columns="size_factors")
o.to_csv(R + "refit_summary.tsv", sep="\t", index=False)
print(o.pivot_table(index=["design", "counts"], columns="norm", values=["up", "down"]).to_string())
