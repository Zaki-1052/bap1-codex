# research/reviews/opus_audit/norm_compare/verify/code/export_csif_bins.py
"""My ESC 1 kb readable-midpoint counts aggregated to 5 kb and 10 kb blocks within each chromosome
(blocks of k consecutive 1 kb bins from the chromosome start; keep blocks with mean readable fraction >= 0.5),
for a ChIPseqSpikeInFree bin-size rerun (csif_bins_verify.R)."""
from pathlib import Path

import numpy as np
import pandas as pd

CNT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/counts")
OUT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in")
LIBS = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", dtype=str)
z = np.load("/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
chrom_idx, rf = [], []
for i in range(1, 20):
    rd = (z[f"mask_chr{i}"] & 1) == 0
    n = rd.size
    nb = (n + 19) // 20
    pad = np.zeros(nb * 20, dtype=np.float32)
    pad[:n] = rd
    rf.append(pad.reshape(nb, 20).mean(axis=1))
    chrom_idx.append(np.full(nb, i))
rf = np.concatenate(rf)
chrom_idx = np.concatenate(chrom_idx)
for mark in ["H2AK119ub", "H3K27me3", "H3K36me2"]:
    sub = LIBS[(LIBS.system == "esc") & (LIBS.mark == mark)]
    M = np.vstack([np.load(CNT / f"{n}.npz")["b1k"] for n in sub.name]).T
    for k in [5, 10]:
        blk = np.concatenate([np.arange((chrom_idx == i).sum()) // k for i in range(1, 20)])
        key = chrom_idx * 10**7 + blk
        _, inv = np.unique(key, return_inverse=True)
        agg = np.vstack([np.bincount(inv, weights=M[:, j]) for j in range(M.shape[1])]).T
        rfm = np.bincount(inv, weights=rf) / np.bincount(inv)
        keep = rfm >= 0.5
        pd.DataFrame(agg[keep].astype(np.int64), columns=sub.name).to_csv(OUT / f"csif_esc_{mark}_bin{k}k.tsv.gz", sep="\t", index=False)
        print(mark, k, int(keep.sum()), agg[keep].sum(axis=0).astype(int).tolist(), flush=True)
