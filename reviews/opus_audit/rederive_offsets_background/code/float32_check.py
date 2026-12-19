# research/reviews/opus_audit/rederive_offsets_background/code/float32_check.py
"""Diagnostic for the <=0.34% per-track total differences from Opus's p99_other_marks.py:
emulate its float32 (10 x nbins) matrix and row sums on chr1 for the 10 adult H3K27ac
tracks, and compare with float64 sums of the same bins."""
import time
import numpy as np, pyBigWig
BIN = 50; c = "chr1"
z = np.load("/data2/codex/work/scratch/opus_audit/rederive_offsets_background/bins_ubctrl.npz")
rd = z[f"cls_{c}"] > 0
rows = []
names = [f"H3K27ac{g}{i}.bw" for g in ("Ctrl", "Mut") for i in range(1, 6)]
for f in names:
    bw = pyBigWig.open(f"/data/rs_256/genomewide_plots/{f}")
    n = bw.chroms(c) // BIN + 1
    out = np.zeros(n, dtype=np.float32)
    a = np.array(bw.intervals(c), dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out[np.minimum(idx, n - 1)] = np.repeat(v, nb)
    rows.append(out)
M = np.vstack(rows)
r = np.r_[rd, np.zeros(M.shape[1] - rd.size, bool)]
s32 = M[:, r].sum(axis=1)
s64 = M[:, r].astype(np.float64).sum(axis=1)
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
for f, a32, a64 in zip(names, s32, s64):
    print(f"{f}\tfloat32 {a32:.6g}\tfloat64 {a64:.6g}\tratio {a32/a64:.6f}")
