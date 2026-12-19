# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/hic_batch_link.py
"""Check that the GENOVA replicate folders correspond to the 250402 (adult) and 250831 (early)
merged maps: compare, for each genotype, the sum over the three replicates of contact ends in
the 25 kb Bap1 block (1 kb, partners within 10 Mb outside the block; hic_retention.py rule) with
the same quantity in repos/hic/<batch>/<genotype>_merged.hic, and also the chr14 1 Mb
whole-chromosome observed totals."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
import hicstraw
import sys
sys.path.insert(0, os.path.dirname(__file__))
from hic_retention import bin_ends, BAP_B  # noqa: E402

REPS = {"adult": "/data2/rs_256/hic/GENOVA/hic/adult_reps", "P13": "/data2/rs_256/hic/GENOVA/hic/P13_reps"}
MERGED = {"250402": "/data2/codex/repos/hic/250402", "250831": "/data2/codex/repos/hic/250831"}


def block_and_total(path):
    h = hicstraw.HiCFile(path)
    L = {c.name: c.length for c in h.getChromosomes()}["chr14"]
    m = h.getMatrixZoomData("chr14", "chr14", "observed", "NONE", "BP", 1000)
    blk = bin_ends(m, L, BAP_B).sum()
    m1 = h.getMatrixZoomData("chr14", "chr14", "observed", "NONE", "BP", 1000000)
    tot = sum(r.counts for r in m1.getRecords(0, L - 1, 0, L - 1) if not np.isnan(r.counts))
    return blk, tot


rows = []
for stage, d in REPS.items():
    for g in ("ctrl", "mut"):
        b = t = 0.0
        for i in (1, 2, 3):
            x, y = block_and_total(f"{d}/{g}_M{i}.hic")
            b += x; t += y  # noqa: E702
        rows.append({"source": f"{stage}_reps_sum", "genotype": g, "bap1_block_ends": b, "chr14_1Mb_total": t})
for batch, d in MERGED.items():
    for g in ("ctrl", "mut"):
        x, y = block_and_total(f"{d}/{g}_merged.hic")
        rows.append({"source": f"merged_{batch}", "genotype": g, "bap1_block_ends": x, "chr14_1Mb_total": y})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(os.path.dirname(__file__), "..", "results", "hic", "batch_link.tsv"), sep="\t", index=False)
print(out.to_string(index=False))
