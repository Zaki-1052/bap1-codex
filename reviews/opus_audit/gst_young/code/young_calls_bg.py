# research/reviews/opus_audit/gst_young/code/young_calls_bg.py
"""Background checks for the 48 pooled-young calls (DESeq2 ~ run + genotype over P13 + P12, union regions).

Prompted by review: the first enrichment used all 237,715 union regions as background, most of which are weak
young windows that cannot be adult calls. Here:
  A. adult-down overlap within union regions that overlap an adult region (in_adult), Fisher test, and
     weighted to the calls' young baseMean deciles (deciles computed among tested in_adult regions);
  B. TSS overlap (any GENCODE vM25 gene TSS inside the region) for the calls against all tested union regions
     reweighted to the calls' baseMean deciles.
Output: results/young_pooled_background.tsv
"""
import gzip
from pathlib import Path

import bioframe as bf
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"

u = pd.read_csv(RES / "regions_union.tsv.gz", sep="\t")
r = pd.read_csv(SCR / "deseq_union_young7v7_run.tsv.gz", sep="\t").merge(u, on="rid")  # tested regions only
r["call"] = r.padj < 0.05
tss = []
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 9)
        if f[2] != "gene":
            continue
        t = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
        tss.append((f[0], t, t + 1))
T = pd.DataFrame(tss, columns=["chrom", "start", "end"])
ov = bf.overlap(r.rename(columns={"a": "start", "b": "end"})[["chrom", "start", "end", "rid"]], T, how="inner",
                suffixes=("", "_t"))
r["has_tss"] = r.rid.isin(ov.rid)

rows = []


def weighted_rate(df, feat, calls):
    dec = pd.qcut(df.baseMean.rank(method="first"), 10, labels=False)
    w = dec[calls].value_counts(normalize=True)
    bg = df[~calls]
    bgdec = dec[~calls]
    return sum(wd * bg.loc[bgdec == d, feat].mean() for d, wd in w.items())


# A. within adult regions
A = r[r.in_adult].reset_index(drop=True)
c = A.call.values
a, b = int(A.adult_sig_down[c].sum()), int(c.sum())
cc, dd = int(A.adult_sig_down[~c].sum()), int((~c).sum())
orr, p = stats.fisher_exact([[a, b - a], [cc, dd - cc]])
rows.append(dict(test="adult_sig_down_within_adult_regions", calls_with=a, calls=b, bg_with=cc, bg=dd,
                 rate_calls=a / b, rate_bg=cc / dd, rate_bg_basemean_matched=weighted_rate(A, "adult_sig_down", c),
                 odds_ratio=orr, fisher_p=p))
# B. TSS overlap, all tested union regions
c = r.call.values
a, b = int(r.has_tss[c].sum()), int(c.sum())
cc, dd = int(r.has_tss[~c].sum()), int((~c).sum())
orr, p = stats.fisher_exact([[a, b - a], [cc, dd - cc]])
rows.append(dict(test="tss_in_region_all_tested_union", calls_with=a, calls=b, bg_with=cc, bg=dd,
                 rate_calls=a / b, rate_bg=cc / dd, rate_bg_basemean_matched=weighted_rate(r, "has_tss", c),
                 odds_ratio=orr, fisher_p=p))
R = pd.DataFrame(rows)
R.to_csv(RES / "young_pooled_background.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R.to_string())
print("calls baseMean median", r.baseMean[c].median(), "tested median", r.baseMean.median(),
      "calls baseMean percentile (median)", float((r.baseMean.rank(pct=True)[c]).median()))
