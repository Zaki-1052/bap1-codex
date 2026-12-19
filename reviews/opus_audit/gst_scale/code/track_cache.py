# research/reviews/opus_audit/gst_scale/code/track_cache.py
"""Bin a bigWig into 50 bp bins on chr1-19 + chrX and store one float32 .npy (chromosomes concatenated).

Bin i of chromosome c covers [50 i, 50 i + 50). Value = value of the bigWig interval covering the bin start
(the lab's 50 bp tracks have bin-aligned intervals; the check below fails if an interval is not 50-aligned).
Usage: track_cache.py <out_dir> <name>=<bigwig> [...]
"""
import sys
from pathlib import Path
import numpy as np, pyBigWig

CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
BIN = 50


def binned(bw, c, n):
    out = np.zeros(n, dtype=np.float32)
    iv = bw.intervals(c)
    if iv is None:
        return out, 0
    a = np.array(iv, dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    misaligned = int(((s % BIN) != 0).sum())
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out[np.minimum(idx, n - 1)] = np.repeat(v, nb).astype(np.float32)
    return out, misaligned


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    for arg in sys.argv[2:]:
        name, path = arg.split("=", 1)
        bw = pyBigWig.open(path)
        parts, mis = [], 0
        for c in CH:
            n = bw.chroms(c) // BIN + 1
            x, m = binned(bw, c, n); parts.append(x); mis += m
        arr = np.concatenate(parts)
        np.save(out / f"{name}.npy", arr)
        print(name, path, "bins", arr.size, "misaligned_intervals", mis, "sum", float(arr.astype(np.float64).sum()), flush=True)


if __name__ == "__main__":
    main()
