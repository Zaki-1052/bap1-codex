# research/reviews/opus_audit/gst_young/verify/code/lab_counts.py
"""Recover the lab's own DiffBind raw counts for the adult 7 v 7 run from its saved normalized counts.

DiffBind 3 (lib.method "full", norm.method "lib") writes normalized = raw / f, f = libsize / mean(libsize).
For each library I estimate f from the data alone as 1 / (smallest positive normalized value), assuming that
a raw count of 1 occurs, then check that normalized * f is integral for every region. The recovered f also
gives the DiffBind library sizes up to a constant. Writes the integer matrix (all chromosomes) for R.
Also compares the recovered raw counts with the auditor's HDF5-based q15 counts (autosomal) as a cross-check.
"""
from pathlib import Path

import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
OUT = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
NC = Path("/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv")
AUD_C = Path("/data2/codex/work/scratch/opus_audit/gst_young/counts_adult_q15.parquet")
AUD_R = Path("/data2/codex/research/reviews/opus_audit/gst_young/results/regions_adult.tsv.gz")

d = pd.read_csv(NC, index_col=0)
libs = [c for c in d.columns if c.startswith("S")]
print("libraries", libs)
rows = []
raw = pd.DataFrame(index=d.index)
for c in libs:
    x = d[c].values
    # smallest positive normalized value corresponds to raw count k (k = 1 unless no region has count 1)
    for k in (1, 2, 3, 4):
        f = k / x[x > 0].min()
        r = x * f
        dev = np.abs(r - np.round(r)).max()
        if dev < 1e-6:
            break
    rows.append(dict(lib=c, f=f, max_dev_from_integer=dev, n_zero=int((x == 0).sum()), total_raw=float(np.round(r).sum())))
    raw[c] = np.round(r).astype(np.int64)
F = pd.DataFrame(rows)
# implied library sizes: f is proportional to libsize; scale so mean(f) = 1 matches DiffBind's definition
F["f_over_mean"] = F.f / F.f.mean()
print(F.to_string())
assert F.max_dev_from_integer.max() < 1e-3, "normalized counts are not integer multiples"
raw.insert(0, "GeneID", d.seqnames + ":" + d.start.astype(str) + "-" + d.end.astype(str))
raw.insert(1, "chrom", d.seqnames.values)
raw.to_csv(OUT / "lab_adult_raw_counts.tsv.gz", sep="\t", index=False)
F.to_csv(RES / "lab_adult_sizefactors.tsv", sep="\t", index=False)

# cross-check with the auditor's counts (autosomal regions; auditor uses 0-based a = start - 1)
reg = pd.read_csv(AUD_R, sep="\t")
C = pd.read_parquet(AUD_C)
assert (C.rid.values == reg.rid.values).all()
reg["GeneID"] = reg.chrom + ":" + (reg.a + 1).astype(str) + "-" + reg.b.astype(str)
name = {"S47ctrl1": "adult_gst_ctrl_250724_1", "S48mut1": "adult_gst_mut_250724_1", "S49ctrl2": "adult_gst_ctrl_250724_2",
        "S50mut2": "adult_gst_mut_250724_2"}
for i in range(1, 6):
    name[f"S{2 * i - 1}ctrl{i}"] = f"adult_gst_ctrl_250917_{i}"
    name[f"S{2 * i}mut{i}"] = f"adult_gst_mut_250917_{i}"
m = raw.set_index("GeneID").loc[reg.GeneID]
cmp = []
for c in libs:
    a = m[c].values
    b = C[name[c]].values
    cmp.append(dict(lib=c, auditor_track=name[c], lab_sum=int(a.sum()), auditor_sum=int(b.sum()),
                    ratio=b.sum() / a.sum(), pearson_log=float(np.corrcoef(np.log1p(a), np.log1p(b))[0, 1]),
                    frac_identical=float((a == b).mean())))
X = pd.DataFrame(cmp)
print(X.to_string())
X.to_csv(RES / "lab_vs_auditor_counts.tsv", sep="\t", index=False)
