# research/reviews/opus_audit/norm_compare/code/lab_percentile.py
"""Method 2: the lab percentile rule (media_normalization/backup_backupnormalization.r).

2a (adult only) uses the plotted tracks themselves: a_l = log2(total signal over readable autosomal 50 bp
   bins of track l). Track shares equal fragment shares to within 0.01 (lab_trace), so this is the scale
   the figures carry.
2b re-applies the rule to fragment coverage, for every system and mark:
   50 bp bins, keep bins nonzero in at least one library of the set, drop the lab manual mask (adult),
   99th percentile per library (R type 7), normalized track = coverage / p99.
   Hence a_l = log2(N_l) - log2(p99_l).
Coverage is integer, so the quantile is computed exactly from a histogram. The share of kept bins tied
at the 99th-percentile value is reported as a degeneracy diagnostic (relevant at ESC depth).
"""
import glob
import re
import sys

import numpy as np
import pandas as pd
import pyBigWig

from config import BIN, CHROMS, COUNTS, LAB_MASK, LABELS_ADULT, MASKS, TRACKS, UNIT, all_libraries


def type7(hist, q):
    """R type-7 quantile from a histogram of nonnegative integer values."""
    n = hist.sum()
    h = (n - 1) * q
    lo = int(np.floor(h))
    cum = np.cumsum(hist)
    v_lo = int(np.searchsorted(cum, lo + 1))
    v_hi = int(np.searchsorted(cum, lo + 2)) if lo + 1 < n else v_lo
    return v_lo + (h - lo) * (v_hi - v_lo)


def chrom_offsets():
    z = np.load(LABELS_ADULT)
    sizes = [z[f"lab_{c}"].size for c in CHROMS]
    return np.concatenate([[0], np.cumsum(sizes)])


def lab_mask_vector(off):
    m = pd.read_csv(LAB_MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    keep = np.ones(off[-1], dtype=bool)
    for i, c in enumerate(CHROMS):
        for s, e in zip(m[m.c == c].s, m[m.c == c].e):
            keep[off[i] + s // BIN: off[i] + (e - 1) // BIN + 1] = False
    return keep


def rule_on_fragments(sub, suffix, off, mask_keep):
    covs = [np.load(COUNTS / f"{n}{suffix}_cov50.npy", mmap_mode="r") for n in sub.name]
    union = np.zeros(covs[0].size, dtype=bool)
    for c in covs:
        union |= np.asarray(c) > 0
    if mask_keep is not None:
        union &= mask_keep
    rows = []
    for n, c, N in zip(sub.name, covs, sub.N):
        v = np.asarray(c)[union]
        hist = np.bincount(v.astype(np.int64))
        p99 = type7(hist, 0.99)
        tied = hist[int(np.floor(p99))] / v.size if p99 == np.floor(p99) else np.nan
        rows.append(dict(name=n, p99_cov=p99, kept_bins=int(union.sum()), frac_bins_at_p99=tied,
                         a_lab_frag=np.log2(N) - np.log2(p99)))
    return pd.DataFrame(rows)


def binned(bw, c, n):
    out = np.zeros(n, dtype=np.float32)
    iv = bw.intervals(c)
    if iv is None:
        return out
    a = np.array(iv, dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out[np.minimum(idx, n - 1)] = np.repeat(v, nb)
    return out


def track_totals(lc):
    mk = np.load(MASKS / "adult.npz")
    rows = []
    for mark, pat in [("H2AK119ub", "H2AK119ub{G}{i}.bw"), ("H3K27ac", "H3K27ac{G}{i}.bw"), ("H3K27me3", "H3K27me3{g}{i}.bw")]:
        for G in ["Ctrl", "Mut"]:
            for f in sorted(glob.glob(str(TRACKS / pat.format(G=G, g=G.lower(), i="[0-9]")))):
                i = re.search(r"(\d+)\.bw$", f).group(1)
                name = f"{mark}Late{G}{i}"
                bw = pyBigWig.open(f)
                tot = 0.0
                for c in CHROMS:
                    rd = mk[f"readable_{c}"]
                    v = binned(bw, c, rd.size)
                    tot += float(v[rd].sum()) * BIN
                rows.append(dict(name=name, track=f, track_total=tot, a_lab_track=np.log2(tot)))
                print(name, f, tot, flush=True)
    return pd.DataFrame(rows)


def main(suffix=""):
    lc = pd.read_csv(UNIT / "results" / f"library_counts{suffix}.tsv", sep="\t")
    off = chrom_offsets()
    mask_keep = lab_mask_vector(off)
    out = []
    for (system, mark), sub in lc.groupby(["system", "mark"], sort=False):
        if mark == "input":
            continue
        r = rule_on_fragments(sub, suffix, off, mask_keep if system == "adult" else None)
        r["system"], r["mark"] = system, mark
        out.append(r)
        print(system, mark, r[["name", "p99_cov", "frac_bins_at_p99", "a_lab_frag"]].round(4).to_string(index=False), flush=True)
    R = pd.concat(out)
    if not suffix:
        T = track_totals(lc)
        R = R.merge(T, on="name", how="left")
    R.to_csv(UNIT / "results" / f"lab_percentile{suffix}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
