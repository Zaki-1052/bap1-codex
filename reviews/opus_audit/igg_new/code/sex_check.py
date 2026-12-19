# research/reviews/opus_audit/igg_new/code/sex_check.py
"""Sex chromosome dosage in the two IgG bigWigs: signal per bp on chrX (whole) and on the chrY short-arm
single-copy region chr Y:0.5-3 Mb, relative to signal per readable autosomal bp (lab hard-masked mm10 non-N
bases per region). A male has one X and one Y (expected ~0.5 x mappability), a female two X and no Y."""
import sys, datetime
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import IGG, CHROMS, cumulative, window_sum
LAB_FASTA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
def nonN(chrom, s, e):
    fai = pd.read_csv(LAB_FASTA + ".fai", sep="\t", header=None, index_col=0)
    length, off, lb, lw = (int(v) for v in fai.loc[chrom, [1, 2, 3, 4]])
    e = min(e, length); n = 0; step = 5_000_000
    with open(LAB_FASTA, "rb") as fh:
        for a in range(s, e, step):
            b = min(a + step, e)
            first = off + (a // lb) * lw + a % lb; last = off + ((b - 1) // lb) * lw + (b - 1) % lb
            fh.seek(first); raw = fh.read(last - first + 1).replace(b"\n", b"")
            n += len(raw) - raw.count(b"N") - raw.count(b"n")
    return n
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
fai = pd.read_csv(LAB_FASTA + ".fai", sep="\t", header=None, index_col=0)
auto_bp = sum(nonN(c, 0, int(fai.loc[c, 1])) for c in CHROMS)
x_bp = nonN("chrX", 0, int(fai.loc["chrX", 1])); y_bp = nonN("chrY", 500_000, 3_000_000)
print("non-N bp: autosomes", auto_bp, "chrX", x_bp, "chrY:0.5-3Mb", y_bp)
for name, p in IGG.items():
    bw = pyBigWig.open(p)
    auto = sum(window_sum(*cumulative(bw, c), 0, bw.chroms()[c]) for c in CHROMS)
    xs = window_sum(*cumulative(bw, "chrX"), 0, bw.chroms()["chrX"])
    ys = window_sum(*cumulative(bw, "chrY"), 500_000, 3_000_000)
    d = auto / auto_bp
    print(name, "chrX density / autosomal density %.3f ; chrY:0.5-3Mb density / autosomal density %.3f" % (xs / x_bp / d, ys / y_bp / d))
