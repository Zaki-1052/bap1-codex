# research/reviews/opus_audit/parmar_method/verify/code/region_means.py
# Independent re-extraction for the parmar_method verification (adversarial check of PM1/PM2).
# Does NOT reuse the unit's fast_tally.py (deepTools port). Instead:
#   - expands each plotted 50 bp bigWig into a per-chromosome 50 bp bin array (missing = 0),
#   - computes the exact per-base integral over each BED interval [start, end) via a cumulative sum,
#   - reports region mean coverage (integral / length). Under limma on log2(x), any per-region
#     constant (e.g. computeMatrix's 2,000-bin length scaling) cancels in logFC and t, so mean
#     coverage tests the same hypothesis as the "length-scaled abundance" up to bin-edge effects.
#   - also reports each track's total integral over chr1-19 (all bins) and over readable bins
#     (labels_50bp.npz code 7 = unreadable), plus the 99th percentile of non-zero 50 bp bins on
#     chr1-19+X outside the lab's manual mask (to confirm the percentile rule on these tracks).
# Usage: python -I region_means.py <out_dir>
import sys, gzip, time
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig

BIN = 50
TRACKS = [f"/data/rs_256/genomewide_plots/H2AK119ub{g}{i}.bw" for g in ("Ctrl", "Mut") for i in range(1, 7)]
BEDS = {
    "me3late": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed",
    "pcgenes": "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed",
}
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
MASK = "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"
AUTOS = [f"chr{i}" for i in range(1, 20)]


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def chrom_bins(bw, chrom, size):
    """50 bp bin array for one chromosome; positions without data are 0."""
    nb = (size + BIN - 1) // BIN
    arr = np.zeros(nb, dtype=np.float64)
    iv = bw.intervals(chrom)
    if not iv:
        return arr
    iv = np.asarray(iv, dtype=np.float64)
    s = iv[:, 0].astype(np.int64)
    e = iv[:, 1].astype(np.int64)
    v = iv[:, 2]
    if np.any(s % BIN) or np.any((e % BIN) & (e != size)):
        raise SystemExit(f"non-50bp-aligned interval in {chrom}")
    bs, be = s // BIN, (e + BIN - 1) // BIN
    lens = be - bs
    idx = np.repeat(np.arange(len(bs)), lens)
    pos = np.arange(lens.sum()) - np.repeat(np.cumsum(lens) - lens, lens) + np.repeat(bs, lens)
    arr[pos] = v[idx]
    return arr


def integral(arr, starts, ends):
    """Exact per-base integral of a 50 bp step function over [start, end)."""
    pad = np.concatenate([arr, [0.0]])          # so x == len(arr)*BIN indexes a zero bin
    cum = np.concatenate([[0.0], np.cumsum(pad * BIN)])

    def F(x):
        b = x // BIN
        if np.any(b > len(arr)):
            raise SystemExit("coordinate beyond chromosome end")
        return cum[b] + (x - b * BIN) * pad[b]

    return F(ends) - F(starts)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    beds = {}
    for k, p in BEDS.items():
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        beds[k] = b
        log(f"{k}: {len(b)} rows from {p}")
    labels = np.load(LABELS)
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    totals = []
    mats = {k: np.full((len(b), len(TRACKS)), np.nan) for k, b in beds.items()}
    for j, t in enumerate(TRACKS):
        bw = pyBigWig.open(t)
        sizes = bw.chroms()
        T_all = T_read = 0.0
        p99_vals = []
        for chrom, size in sizes.items():
            arr = chrom_bins(bw, chrom, size)
            if chrom in AUTOS:
                lab = labels[f"lab_{chrom}"]
                n = min(len(lab), len(arr))
                T_all += arr.sum() * BIN
                T_read += arr[:n][lab[:n] != 7].sum() * BIN
            if chrom in AUTOS + ["chrX"]:
                keep = np.ones(len(arr), bool)
                for _, m in mask[mask.chrom == chrom].iterrows():
                    keep[m.start // BIN:(m.end + BIN - 1) // BIN] = False
                x = arr[keep]
                p99_vals.append(x[x > 0])
            for k, b in beds.items():
                sel = np.flatnonzero(b.chrom.values == chrom)
                if len(sel) == 0:
                    continue
                st = b.start.values[sel].astype(np.int64)
                en = np.minimum(b.end.values[sel].astype(np.int64), size)
                mats[k][sel, j] = integral(arr, st, en) / (en - st)
        p99 = float(np.quantile(np.concatenate(p99_vals), 0.99))
        totals.append(dict(track=Path(t).stem, T_chr1_19_all=T_all, T_chr1_19_readable=T_read, p99_nonzero_masked=p99))
        log(f"{Path(t).stem}: T_all={T_all:.6g} T_readable={T_read:.6g} p99={p99:.4f}")
        bw.close()
    pd.DataFrame(totals).to_csv(out / "track_totals.tsv", sep="\t", index=False)
    for k, b in beds.items():
        df = b.copy()
        for j, t in enumerate(TRACKS):
            df[Path(t).stem.replace("H2AK119ub", "")] = mats[k][:, j]
        df.to_csv(out / f"{k}_region_means.tsv.gz", sep="\t", index=False, compression="gzip")
        log(f"wrote {k}: {len(df)} rows, rows with no chrom in track: {int(np.isnan(mats[k][:,0]).sum())}")


if __name__ == "__main__":
    main()
