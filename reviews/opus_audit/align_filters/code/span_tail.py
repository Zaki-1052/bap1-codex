# research/reviews/opus_audit/align_filters/code/span_tail.py
"""Bowtie2's default -X 500 drops pairs longer than 500 bp before any filter. The dropped mass
cannot be counted from these BAMs or from Astra's realignments (same default). Extrapolate it from
each library's fragment-length histogram: fit log(count) ~ span over 350-490 bp (10 bp bins) and
integrate the fitted exponential beyond 500 bp, as a fraction of retained autosomal pairs.
A rough indicator only; nucleosome periodicity makes the tail non-exponential.
Usage: python span_tail.py"""
import numpy as np
import pandas as pd
H = "/data2/codex/research/reviews/opus_audit/align_filters"
q = pd.read_csv(f"{H}/results/library_qc.tsv", sep="\t")
rows = []
for r in q.itertuples(index=False):
    x = np.arange(350, 500, 10)
    y = np.array([getattr(r, f"h{v}") for v in x], float)
    ok = y > 0
    b, a = np.polyfit(x[ok] + 5, np.log(y[ok]), 1)
    tail = np.exp(a) * np.exp(b * 500) / (-b) / 10 if b < 0 else np.nan   # per-10-bp density -> per bp
    rows.append({"lib": r.lib, "mark": r.mark, "genotype": r.genotype, "pair": r.pair,
                 "frac_450_500": r.frac_span_ge450, "decay_per_100bp": float(np.exp(b * 100)),
                 "extrapolated_frac_gt500": tail / r.n_pairs_autosomal})
t = pd.DataFrame(rows)
t.round(5).to_csv(f"{H}/results/span_tail_extrapolation.tsv", sep="\t", index=False)
print(t.groupby(["mark", "genotype"])[["frac_450_500", "extrapolated_frac_gt500"]].mean().round(4).to_string())
p = t.pivot_table(index=["mark", "pair"], columns="genotype", values="extrapolated_frac_gt500")
print("mutant minus control, extrapolated >500 bp fraction, by pair:")
print((p["mut"] - p["ctrl"]).round(4).to_string())
