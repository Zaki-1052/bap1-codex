# research/reviews/opus_audit/code_delegates_1/code/c6_make_share_matrices.py
"""Audit check C6 (part 1): write copies of lab_trace region matrices on the readable-coverage-share scale
(coverage / readable coverage total * 1e6) instead of coverage / fragment count, so that region_limma.R
can be rerun unchanged on them. rnorm matrices are copied as is. Originals untouched."""
from pathlib import Path
import pandas as pd
LT = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c6_share_matrices")
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
cs = pd.read_csv(LT / "class_sums.tsv", sep="\t")
for s in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
    for t, sc in [("frag_all", "depth_all"), ("frag_q30u", "depth_q30u")]:
        tot = cs[cs.type == t].set_index("lib")[READABLE].sum(axis=1)
        d = pd.read_csv(LT / f"region_sums_{s}_{t}.tsv.gz", sep="\t").drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)
        d[LIBS] = d[LIBS] / (tot[LIBS].to_numpy() / 1e6)
        d.to_csv(OUT / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t", index=False)
    pd.read_csv(LT / f"region_matrix_{s}_rnorm.tsv.gz", sep="\t").to_csv(OUT / f"region_matrix_{s}_rnorm.tsv.gz", sep="\t", index=False)
print("written", sorted(p.name for p in OUT.iterdir()))
