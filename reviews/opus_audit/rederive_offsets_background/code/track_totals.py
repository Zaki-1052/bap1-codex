# research/reviews/opus_audit/rederive_offsets_background/code/track_totals.py
"""Blind re-derivation, part (a): total signal of each plotted lab track.

For every adult plotted track in /data/rs_256/genomewide_plots/ (H2AK119ub, H3K27ac,
H3K27me3) sum the per-50-bp-bin signal over chr1-19:
  * total_readable : bins readable in the lab hard-masked FASTA (my build_bins.py mask)
  * total_all      : every autosomal bin
  * total_unreadable
Per-bin value = mean of the per-base bigWig values in the bin (NaN = 0); for
bamCoverage 50 bp bins this equals the bin value. Also reports the fraction of
intervals not aligned to the 50 bp grid, and the 99th percentile of non-zero
readable bins (diagnostic only; the lab rule uses a different bin set).
Saves chr19 1 kb sums per track for the identity check.
"""
import argparse
import sys
import time

import numpy as np
import pandas as pd
import pyBigWig

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
ROOT = "/data/rs_256/genomewide_plots"


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def track_list():
    rows = []
    for i in range(1, 7):
        rows += [("ub", "ctrl", i, f"{ROOT}/H2AK119ubCtrl{i}.bw"), ("ub", "mut", i, f"{ROOT}/H2AK119ubMut{i}.bw")]
    for i in range(1, 6):
        rows += [("ac", "ctrl", i, f"{ROOT}/H3K27acCtrl{i}.bw"), ("ac", "mut", i, f"{ROOT}/H3K27acMut{i}.bw")]
    for i in range(1, 5):
        rows += [("me3", "ctrl", i, f"{ROOT}/H3K27me3ctrl{i}.bw"), ("me3", "mut", i, f"{ROOT}/H3K27me3mut{i}.bw")]
    return rows


def one(args):
    mark, cond, rep, path, binsfile = args
    z = np.load(binsfile)
    bw = pyBigWig.open(path)
    chroms = bw.chroms()
    tot_r = tot_a = 0.0
    nonaligned = 0
    nint = 0
    nonzero_vals = []
    chr19_kb = None
    for c in CHROMS:
        if c not in chroms:
            raise ValueError(f"{path} lacks {c}")
        cls = z[f"cls_{c}"]
        nb = cls.size
        L = chroms[c]
        v = bw.values(c, 0, L, numpy=True)
        v = np.nan_to_num(v, nan=0.0).astype(np.float64)
        pad = nb * BIN - L
        if pad:
            v = np.concatenate([v, np.zeros(pad)])
        binv = v.reshape(nb, BIN).sum(axis=1) / BIN
        readable = cls > 0
        tot_r += binv[readable].sum()
        tot_a += binv.sum()
        nz = binv[readable & (binv > 0)]
        nonzero_vals.append(nz.astype(np.float32))
        # grid alignment check on the first 20000 intervals
        iv = bw.intervals(c, 0, min(L, 20_000_000))
        if iv:
            st = np.array([x[0] for x in iv]); en = np.array([x[1] for x in iv])
            nint += st.size
            nonaligned += int(((st % BIN) != 0).sum() + (((en % BIN) != 0) & (en != L)).sum())
        if c == "chr19":
            nkb = (nb + 19) // 20
            b2 = np.concatenate([binv, np.zeros(nkb * 20 - nb)])
            chr19_kb = b2.reshape(nkb, 20).sum(axis=1)
    bw.close()
    allnz = np.concatenate(nonzero_vals)
    p99 = float(np.quantile(allnz, 0.99))
    return dict(mark=mark, cond=cond, rep=rep, path=path, total_readable=tot_r, total_all=tot_a,
                total_unreadable=tot_a - tot_r, frac_unreadable=(tot_a - tot_r) / tot_a,
                p99_nonzero_readable=p99, intervals_checked=nint, nonaligned_ends=nonaligned), chr19_kb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bins", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chr19", required=True)
    ap.add_argument("--shard", default="0/1", help="i/n: process every n-th job starting at i (run shards as separate processes; multiprocessing semaphores are unavailable in this sandbox)")
    a = ap.parse_args()
    log(f"args {vars(a)}")
    si, sn = (int(x) for x in a.shard.split("/"))
    jobs = [r + (a.bins,) for r in track_list()][si::sn]
    res = []
    for j in jobs:
        log(f"start {j[3]}")
        res.append(one(j))
    rows = [r[0] for r in res]
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False)
    kb = {f"{r[0]['mark']}_{r[0]['cond']}{r[0]['rep']}": r[1] for r in res}
    np.savez_compressed(a.chr19, **kb)
    log("\n" + df.drop(columns="path").to_string())
    log("done")


if __name__ == "__main__":
    sys.exit(main())
