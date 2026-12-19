# research/reviews/opus_audit/gst_scale/code/frags.py
"""Shared helpers: load GST fragments from Astra's HDF5 files and count fragments overlapping intervals.

Fragment = one proper autosomal pair: [start, start+length) on the reference (0-based, half-open).
Filters: min MAPQ, optional unique-endpoint flag (exact start/length duplicates collapsed, highest MAPQ kept).
Overlap count for interval [a, b): fragments with start < b and end > a.
"""
import numpy as np, pandas as pd, h5py

AUT = [f"chr{i}" for i in range(1, 20)]


def load(h5path, minq=0, unique=False, chroms=AUT):
    """Return {chrom: (sorted starts, sorted ends, midpoints sorted)} for fragments passing filters."""
    out = {}
    with h5py.File(h5path, "r") as h:
        for c in chroms:
            g = h[c]
            s = g["start"][:].astype(np.int64)
            L = g["length"][:].astype(np.int64)
            keep = g["mapq"][:] >= minq
            if unique:
                keep &= g["unique"][:]
            s = s[keep]; e = s + L[keep]
            mid = s + L[keep] // 2
            out[c] = (np.sort(s), np.sort(e), np.sort(mid))
    return out


def count_overlap(fr, chrom, a, b):
    """Fragments overlapping [a, b) for arrays a, b (0-based half-open) on one chromosome."""
    if chrom not in fr:
        return np.full(len(a), np.nan)
    s, e, _ = fr[chrom]
    return (np.searchsorted(s, b, side="left") - np.searchsorted(e, a, side="right")).astype(np.int64)


def count_mid(fr, chrom, a, b):
    """Fragments whose midpoint lies in [a, b)."""
    if chrom not in fr:
        return np.full(len(a), np.nan)
    m = fr[chrom][2]
    return (np.searchsorted(m, b, side="left") - np.searchsorted(m, a, side="left")).astype(np.int64)


def count_table(fr, df, chrom_col="chrom", a_col="a", b_col="b", how="overlap"):
    """Counts for a table of intervals; rows on non-loaded chromosomes get NaN."""
    res = np.full(len(df), np.nan)
    f = count_overlap if how == "overlap" else count_mid
    for c, idx in df.groupby(chrom_col).indices.items():
        sub = df.iloc[idx]
        res[idx] = f(fr, c, sub[a_col].to_numpy(np.int64), sub[b_col].to_numpy(np.int64))
    return res
