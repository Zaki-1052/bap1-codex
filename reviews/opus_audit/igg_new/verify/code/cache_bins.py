# research/reviews/opus_audit/igg_new/verify/code/cache_bins.py
"""Verifier (igg_new/verify): bin the two IgG bigWigs to the 50 bp grid of labels_50bp.npz.
Independent of O5 (np.add.at painting) and of the unit's bwsum.py (cumulative integral):
uses pyBigWig.values(numpy=True) per base, NaN -> 0, reshape and sum per 50 bp bin.
Output: scratch npz with per-bin value*bp sums for chr1-19.
"""
import sys, numpy as np, pyBigWig
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
out = {}
for name, path in [("igg1", "/data2/codex/repos/new/igv/IgGnegCtrl1.bw"), ("igg2", "/data2/codex/repos/new/igv/IgGnegCtrl2.bw")]:
    bw = pyBigWig.open(path)
    tot = 0.0
    for c in CH:
        L = bw.chroms(c); nb = z[f"lab_{c}"].size
        assert (L + BIN - 1) // BIN == nb, (c, L, nb)
        v = bw.values(c, 0, L, numpy=True)
        v = np.nan_to_num(v, nan=0.0).astype(np.float64)
        pad = np.zeros(nb * BIN); pad[:L] = v
        b = pad.reshape(nb, BIN).sum(1)
        out[f"{name}_{c}"] = b.astype(np.float32); tot += b.sum()
        del v, pad
    print(name, "autosomal value*bp sum", tot, flush=True)
np.savez_compressed("/data2/codex/work/scratch/opus_audit/igg_new_verify/igg_bins50.npz", **out)
print("done")
