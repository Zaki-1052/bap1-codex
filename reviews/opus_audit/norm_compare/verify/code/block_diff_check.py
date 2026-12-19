# research/reviews/opus_audit/norm_compare/verify/code/block_diff_check.py
"""Why do my ESC 10 kb blocks (231,389) differ from the unit's (231,395)? Compare float32 and float64 block means
of the 1 kb readable fraction (unit: R double from esc_bins1k.tsv.gz rf; mine: float32 from the mask)."""
import numpy as np
import pandas as pd

k1 = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare/matrices/esc_bins1k.tsv.gz", sep="\t")
blk = k1.groupby("chrom", sort=False).cumcount() // 10
g = k1.chrom.astype(str) + "_" + blk.astype(str)
unit_rf = k1.rf.astype(np.float64).groupby(g, sort=False).mean()
mine_rf = k1.rf.astype(np.float32).groupby(g, sort=False).sum().astype(np.float32) / k1.rf.groupby(g, sort=False).size().astype(np.float32)
print("unit keep", int((unit_rf >= 0.5).sum()), "float32 keep", int((mine_rf >= 0.5).sum()))
near = (unit_rf - 0.5).abs() < 1e-6
print("blocks with mean within 1e-6 of 0.5:", int(near.sum()))
print("disagreeing blocks:", int(((unit_rf >= 0.5) != (mine_rf >= 0.5)).sum()))

# my export's rule: float32 rf from the mask, float64 bincount mean
z = np.load("/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
rf = []
for i in range(1, 20):
    rd = (z[f"mask_chr{i}"] & 1) == 0
    n = rd.size
    nb = (n + 19) // 20
    pad = np.zeros(nb * 20, dtype=np.float32)
    pad[:n] = rd
    rf.append(pad.reshape(nb, 20).mean(axis=1))
rf = np.concatenate(rf)
mine = pd.Series(rf.astype(np.float64)).groupby(g.to_numpy(), sort=False).mean()
mine = mine.reindex(unit_rf.index)
dis = (unit_rf >= 0.5) != (mine >= 0.5)
print("my-export rule keep", int((mine >= 0.5).sum()), "disagreeing", int(dis.sum()),
      "all disagreeing within 1e-6 of 0.5:", bool(near[dis].all()))
