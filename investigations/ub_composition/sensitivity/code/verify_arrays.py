# research/investigations/ub_composition/sensitivity/code/verify_arrays.py
"""Independent check of labels_50bp_extra.npz on random bins (seed 20261219).

dac: recomputed with bioframe.closest from each bin [start, end) to the (unmerged) control H3K27ac
peaks; class 0 if the bin overlaps a peak, else class of the distance from the bin centre to the nearest
peak edge (bioframe distance is bin-edge based, so centre distance = edge distance + 25 bp, or the
appropriate offset; recomputed here directly from the closest peak coordinates).
tierN/tierT: recomputed by direct coordinate predicates against results/gene_expression_tiers.tsv.
"""
import sys
from pathlib import Path

import bioframe as bf
import numpy as np
import pandas as pd

BIN = 50
EDGES = np.array([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000])
R = Path("/data2/codex/work/retained/opus/ub_composition")
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
HERE = Path(__file__).resolve().parent.parent


def main(n=20000):
    zf = np.load(R / "labels_50bp_extra.npz")
    z = {k: zf[k] for k in zf.files}  # decompress once; NpzFile item access re-reads the array every time
    genes = pd.read_csv(HERE / "results" / "gene_expression_tiers.tsv", sep="\t")
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    rng = np.random.default_rng(20261219)
    chroms = [f"chr{i}" for i in range(1, 20)]
    sizes = np.array([z[f"dac_{c}"].size for c in chroms])
    pick_c = rng.choice(len(chroms), size=n, p=sizes / sizes.sum())
    rows = []
    for ci, c in enumerate(chroms):
        k = int((pick_c == ci).sum())
        b = rng.integers(0, sizes[ci], size=k)
        rows.append(pd.DataFrame({"chrom": c, "bin": b}))
    q = pd.concat(rows, ignore_index=True)
    q["id"] = np.arange(len(q))
    q["start"] = q.bin * BIN
    q["end"] = q.start + BIN
    q["dac_arr"] = [z[f"dac_{c}"][b] for c, b in zip(q.chrom, q.bin)]
    q["tierN_arr"] = [z[f"tierN_{c}"][b] for c, b in zip(q.chrom, q.bin)]
    q["tierT_arr"] = [z[f"tierT_{c}"][b] for c, b in zip(q.chrom, q.bin)]
    cl = bf.closest(q[["chrom", "start", "end", "id"]], ac, suffixes=("", "_p"), k=2)
    centre = cl.start + BIN // 2
    overlap = (cl.start_p < cl.end) & (cl.end_p > cl.start)
    d = np.where(centre < cl.start_p, cl.start_p - centre, np.where(centre >= cl.end_p, centre - cl.end_p, 0))
    cl["ovl"] = overlap
    cl["dcent"] = d
    g = cl.groupby("id", sort=False).agg(any_ovl=("ovl", "any"), dmin=("dcent", "min")).reset_index()
    q = q.merge(g, on="id", how="left")
    q["dac_chk"] = np.where(q.any_ovl, 0, np.minimum(1 + np.searchsorted(EDGES, q.dmin.fillna(1e12), side="left"), len(EDGES) + 1))
    bad_d = q[q.dac_chk != q.dac_arr]
    # tiers by direct predicate
    for tcol in ["tierN", "tierT"]:
        chk = []
        for c, s in zip(q.chrom, q.start):
            gg = genes[(genes.chrom == c) & (genes.start < s + BIN) & (genes.end > s)]
            chk.append(int(gg[tcol].max()) if len(gg) else 0)
        q[f"{tcol}_chk"] = chk
    bad_t = q[(q.tierN_chk != q.tierN_arr) | (q.tierT_chk != q.tierT_arr)]
    print(f"bins checked {len(q)}; dac mismatches {len(bad_d)}; tier mismatches {len(bad_t)}")
    print("dac distribution", q.dac_arr.value_counts().sort_index().to_dict())
    if len(bad_d):
        print(bad_d.head(20).to_string())
    if len(bad_t):
        print(bad_t.head(20).to_string())
    q.to_csv(HERE / "results" / "verify_arrays_sample.tsv.gz", sep="\t", index=False)
    return 1 if (len(bad_d) or len(bad_t)) else 0


if __name__ == "__main__":
    sys.exit(main())
