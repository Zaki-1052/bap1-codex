# research/reviews/opus_audit/genotype_sweep_chromatin/count_bigwig.py
"""Bigwig proxy counts for libraries without a BAM on EC2 (and for validation libraries).

The lab *_norm.bw tracks are 50 bp bins whose values are integer multiples of one unit
(unit = read-overlap count x library scale factor). For each track: unit = smallest non-zero
value on chr14:30-33 Mb (checked to be the quantum: every value there must be an integer
multiple within a relative 1e-5, allowing float32 rounding). Window sums are in units x (overlapped bases / 50), i.e. read-bin
overlaps, not fragments. calibrate.py converts them to effective fragments using libraries
that have both a BAM and a bigwig. Windows are the same as count_bam.py.
Sex: sums over chrX and chrY relative to chr19 (exact per-base sums / 50 / unit).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
from count_bam import WIN  # noqa: E402


def unit_of(bw):
    iv = bw.intervals("chr14", 30000000, 33000000)
    v = np.array([x for _, _, x in iv], dtype=float)
    v = v[v > 0]
    u = v.min()
    r = v / u
    dev = (np.abs(r - np.round(r)) / np.maximum(r, 1.0)).max()  # relative: float32 rounding grows with r
    return u, dev


def wsum(bw, chrom, s, e, unit):
    tot = 0.0
    for a, b, x in bw.intervals(chrom, s, e) or []:
        a, b = max(a, s), min(b, e)
        tot += x * (b - a) / 50.0
    return tot / unit


def chrom_sum(bw, chrom, unit):
    L = bw.chroms(chrom)
    if L is None:
        return float("nan")
    s = bw.stats(chrom, 0, L, type="sum", exact=True)[0]
    return (s or 0.0) / 50.0 / unit


def main():
    lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
    lib = lib[lib.source == "bigwig"]
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), len(lib), "bigwigs", flush=True)
    rows = []
    for _, r in lib.iterrows():
        bw = pyBigWig.open(r["path"])
        u, dev = unit_of(bw)
        if dev > 1e-5:
            raise SystemExit(f"{r['library']}: values not integer multiples of unit {u} (max dev {dev})")
        res = {"library": r["library"], "role": r["role"], "path": r["path"], "unit": u, "unit_dev": dev}
        for name, ivs in WIN.items():
            res[f"bw_{name}"] = sum(wsum(bw, c, s, e, u) for c, s, e in ivs)
        c19 = chrom_sum(bw, "chr19", u)
        res["bw_chrX_over_chr19"] = chrom_sum(bw, "chrX", u) / c19
        res["bw_chrY_over_chr19"] = chrom_sum(bw, "chrY", u) / c19
        rows.append(res)
        print(r["library"], round(res["bw_core"], 1), round(res["bw_Ldist"] + res["bw_prom"] + res["bw_R"], 1), flush=True)
    pd.DataFrame(rows).to_csv(OUT / "bigwig_counts.tsv", sep="\t", index=False)
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "wrote", len(rows), flush=True)


if __name__ == "__main__":
    sys.exit(main())
