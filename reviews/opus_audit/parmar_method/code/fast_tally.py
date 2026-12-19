# research/reviews/opus_audit/parmar_method/code/fast_tally.py
"""Independent numpy reimplementation of the lab's length-scaled abundance.

Mirrors deepTools 3.5.6 computeMatrix scale-regions --upstream 0 --downstream 0
--regionBodyLength 20000 (bin size 10 -> 2000 bins) --missingDataAsZero
--skipZeros, followed by a per-sample sum over the 2000 bins (heatmapper.py
coverage_from_big_wig / coverage_from_array, read for this purpose):
  * per-base values from bw.values over the whole BED span (BED12 blocks are
    ignored, as computeMatrix does without --metagene), NaN -> 0;
  * bin edges np.linspace(0, L, 2000, endpoint=False, dtype=int) plus L, each
    bin at least 1 base, bin value = mean of its bases;
  * regions shorter than the bin size (10 bp) give zeros; chromosomes absent
    from the bigWig give zeros; rows that are zero in every sample are dropped.
Used to cross-check computeMatrix on the same regions and tracks.

Usage: python fast_tally.py <regions.bed> <out.tsv.gz> [track_dir]
"""
import sys

import numpy as np
import pandas as pd
import pyBigWig

NBINS = 2000
BINSIZE = 10
LIBS = [f"H2AK119ub{g}{i}" for g in ("Ctrl", "Mut") for i in range(1, 7)]


def region_sum(bw, chroms, chrom, start, end):
    L = end - start
    if L < BINSIZE or chrom not in chroms:
        return 0.0
    e = min(end, chroms[chrom])
    vals = np.zeros(L)
    if e > start:
        v = np.asarray(bw.values(chrom, start, e), dtype=float)
        vals[: e - start] = v
    vals[np.isnan(vals)] = 0.0
    pos = np.linspace(0, L, NBINS, endpoint=False, dtype=int)
    pos = np.append(pos, L)
    s = pos[:-1]
    t = np.maximum(pos[1:], s + 1)
    cs = np.concatenate([[0.0], np.cumsum(vals)])
    # clip t to L (a 1-base minimum can only exceed L when L < NBINS at the last bin)
    t = np.minimum(t, L)
    s = np.minimum(s, L - 1)
    means = (cs[t] - cs[s]) / (t - s)
    return float(means.sum())


def main():
    bed, out = sys.argv[1], sys.argv[2]
    tdir = sys.argv[3] if len(sys.argv) > 3 else "/data/rs_256/genomewide_plots"
    regions = pd.read_csv(bed, sep="\t", header=None, usecols=[0, 1, 2], comment="#")
    regions.columns = ["chrom", "start", "end"]
    res = np.zeros((len(regions), len(LIBS)))
    for j, lib in enumerate(LIBS):
        bw = pyBigWig.open(f"{tdir}/{lib}.bw")
        chroms = bw.chroms()
        for i, (c, s, e) in enumerate(regions.itertuples(index=False)):
            res[i, j] = region_sum(bw, chroms, c, int(s), int(e))
        bw.close()
        print(f"{lib} done", flush=True)
    df = pd.concat([regions, pd.DataFrame(res, columns=LIBS)], axis=1)
    keep = df[LIBS].sum(axis=1) > 0
    print(f"regions {len(df)}, kept (non-zero in some sample) {keep.sum()}")
    df[keep].to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
