# research/reviews/opus_audit/igg_new/code/atoh1_other_marks.py
"""Advisor check: do other control CUT&RUN tracks (H3K9me3, H3K27me1, P12 and old H2AK119ub, SUZ12, EZH2;
/media/rs_256/anjali_tests/pearson_corr, genotypes as labelled, Cre status unknown) show the same sharp pileup at
the Atoh1 3' bins chr6:64,733,500-64,735,000 as the IgG tracks? If heterochromatin or Polycomb marks pile up on
exactly those bins, the IgG pileup cannot be attributed to transgene DNA without a Cre-negative IgG reference.
Reports, per track: 10 kb Atoh1 window / +-1 Mb density, the 500 bp profile over flank density, and the
3'-bins (64,733,500-64,735,000) mean over the mean of the rest of the 10 kb window (sharpness)."""
import sys, datetime
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import IGG, cumulative, window_sum
D = "/media/rs_256/anjali_tests/pearson_corr/"
TR = {**IGG, **{n: D + n + ".bw" for n in ["H3K9me3ctrl1", "H3K9me3ctrl2", "H3K27me1ctrl1", "H3K27me1ctrl2",
                                           "H2AK119ubP12ctrl1", "H2AK119ubP12ctrl2", "H2AK119ubOldCtrl1", "H2AK119ubOldCtrl2",
                                           "SUZ12", "EZH2", "H3K27me3ctrl1", "H3K27me3ctrl2"]}}
OUT = Path(__file__).resolve().parents[1] / "results"
s, e, pad = 64725000, 64735000, 1_000_000
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
rows, prof = [], {}
for name, p in TR.items():
    bw = pyBigWig.open(p)
    x, y = cumulative(bw, "chr6")
    fd = (window_sum(x, y, s - pad, s) + window_sum(x, y, e, e + pad)) / (2 * pad)
    edges = np.arange(s, e + 1, 500, dtype=float)
    b = np.diff(np.interp(edges, x, y)) / 500 / fd
    prof[name] = b
    three = (edges[:-1] >= 64733500) & (edges[:-1] < 64735000)
    rows.append(dict(track=name, window10kb_over_flank=window_sum(x, y, s, e) / (e - s) / fd,
                     max500_over_flank=b.max(), max500_bin=int(edges[:-1][b.argmax()]),
                     three_prime_bins_mean=b[three].mean(), rest_of_window_mean=b[~three].mean(),
                     sharpness=b[three].mean() / b[~three].mean() if b[~three].mean() > 0 else np.inf))
R = pd.DataFrame(rows)
R.to_csv(OUT / "atoh1_other_marks.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.round(2).to_string(index=False))
P = pd.DataFrame(prof, index=np.arange(s, e, 500)).T
print("\n500 bp profile (signal per bp / +-1 Mb flank density), chr6:64.725-64.735 Mb:\n", P.round(1).to_string())
