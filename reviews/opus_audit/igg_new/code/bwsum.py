# research/reviews/opus_audit/igg_new/code/bwsum.py
"""Shared helpers for the igg_new audit unit.

Per-bin signal sums from a bigWig are computed from the exact cumulative integral of the
piecewise-constant track: F(x) = integral of signal from 0 to x, linear inside each interval.
Bin sums are F(bin end) - F(bin start). This is an independent implementation from the
np.add.at painting used in investigations/ub_composition/code/igg_background.py.
"""
import numpy as np
import pyBigWig

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
IGG = {
    "IgGnegCtrl1": "/data2/codex/repos/new/igv/IgGnegCtrl1.bw",
    "IgGnegCtrl2": "/data2/codex/repos/new/igv/IgGnegCtrl2.bw",
}
UB_TRACKS = {f"H2AK119ub{g}{i}": f"/data/rs_256/genomewide_plots/H2AK119ub{g}{i}.bw"
             for g in ("Ctrl", "Mut") for i in range(1, 7)}


def cumulative(bw, chrom):
    """Breakpoints (x) and cumulative integral (y) of a bigWig chromosome; fails loudly if unsorted."""
    iv = bw.intervals(chrom)
    if iv is None or len(iv) == 0:
        raise RuntimeError(f"no intervals on {chrom}")
    a = np.asarray(iv, dtype=np.float64)
    s, e, v = a[:, 0], a[:, 1], a[:, 2]
    if np.any(e <= s) or np.any(s[1:] < e[:-1]):
        raise RuntimeError(f"{chrom}: intervals not sorted / non-overlapping")
    area = v * (e - s)
    f_end = np.cumsum(area)
    f_start = f_end - area
    x = np.empty(2 * s.size)
    y = np.empty(2 * s.size)
    x[0::2], x[1::2] = s, e
    y[0::2], y[1::2] = f_start, f_end
    return x, y


def window_sum(x, y, start, end):
    """Exact signal integral over [start, end)."""
    return float(np.interp(end, x, y) - np.interp(start, x, y))


def bin_sums(bw, chrom, nbins, width=BIN):
    """Signal integral (value x bp) in consecutive bins of `width` bp starting at 0."""
    x, y = cumulative(bw, chrom)
    edges = np.arange(nbins + 1, dtype=np.float64) * width
    f = np.interp(edges, x, y)
    return np.diff(f)


def load_labels():
    z = np.load(LABELS)
    return {c: z[f"lab_{c}"] for c in CHROMS}, {c: z[f"rf_{c}"] for c in CHROMS}
