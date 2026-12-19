# research/reviews/opus_audit/offset_marks/code/float32_check.py
"""Opus p99_other_marks.py summed float32 bins (M[:, rd].sum(axis=1) on a float32 matrix). Compare that sum
with a float64 sum for the adult H3K27ac replicate-1 pair (2024-01-03), using Opus's own readable mask
(labels_50bp.npz lab < 7) and bin count (chrom_len // 50 + 1)."""
import numpy as np, pyBigWig, sys
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/offset_marks/code")
from audit_sets import binned
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
for f in ["/data/rs_256/genomewide_plots/H3K27acCtrl1.bw", "/data/rs_256/genomewide_plots/H3K27acMut1.bw"]:
    bw = pyBigWig.open(f); t32 = 0.0; t64 = 0.0
    for c in [f"chr{i}" for i in range(1, 20)]:
        n = bw.chroms(c) // 50 + 1
        v = binned(bw, c, (bw.chroms(c)+49)//50, f)
        v = np.r_[v, np.zeros(n - v.size, np.float32)]
        lab = z[f"lab_{c}"]; rd = lab[:n] < 7 if lab.size >= n else np.r_[lab < 7, np.zeros(n - lab.size, bool)]
        M = np.vstack([v, v])
        t32 += M[:, :rd.size][:, rd].sum(axis=1)[0] * 50
        t64 += v[:rd.size][rd].astype(np.float64).sum() * 50
    print(f.split('/')[-1], t32, t64, t32 / t64)
