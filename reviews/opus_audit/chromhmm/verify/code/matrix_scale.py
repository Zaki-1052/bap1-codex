# research/reviews/opus_audit/chromhmm/verify/code/matrix_scale.py
"""Lab-scale genotype effect read directly from the lab's own deepTools matrices (the figure inputs).

Independent of the auditor's h5 repacks and readable-bin mask: each matrix row is one state segment,
12 (or 8/10) samples x 1000 bins of 10 bp (+-5 kb around the segment centre, missing data = 0).
Per sample: mean over all rows and all 1000 bins ("window"), and over the central 100 bins (+-500 bp, "centre").
Effects: log2(mean mutant / mean control), pooled and within collection date (track -> date from the
O1 p99 table, keyed by sample label + '.bw'). Also leave-one-library-out on the pooled window effect.
Streams the gzip by chunks; never loads the whole matrix.
Usage: python -I matrix_scale.py OUT.tsv MATRIX.gz [MATRIX.gz ...]
"""
import gzip
import json
import sys
from itertools import combinations

import numpy as np
import pandas as pd

META = "/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv"


def per_sample_means(path):
    with gzip.open(path, "rt") as fh:
        hdr = json.loads(fh.readline()[1:])
    labels = hdr["sample_labels"]
    bnd = hdr["sample_boundaries"]
    ncol = bnd[-1]
    tot = np.zeros(ncol)
    nrow = 0
    reader = pd.read_csv(path, sep="\t", header=None, skiprows=1, chunksize=2000,
                         usecols=list(range(6, 6 + ncol)), dtype=np.float64, compression="gzip")
    for ch in reader:
        a = ch.to_numpy()
        if a.shape[1] != ncol:
            sys.exit(f"{path}: {a.shape[1]} cols vs header {ncol}")
        tot += np.nansum(a, axis=0)
        nrow += a.shape[0]
    if nrow != hdr["group_boundaries"][-1]:
        sys.exit(f"{path}: {nrow} rows vs header {hdr['group_boundaries'][-1]}")
    rows = []
    for i, lab in enumerate(labels):
        blk = tot[bnd[i]:bnd[i + 1]]
        n = blk.size
        c0, c1 = n // 2 - 50, n // 2 + 50
        rows.append(dict(label=lab, window=blk.sum() / (nrow * n), centre=blk[c0:c1].sum() / (nrow * (c1 - c0))))
    return pd.DataFrame(rows), nrow


def main():
    out = sys.argv[1]
    meta = pd.read_csv(META, sep="\t")
    meta["label"] = meta.track.str.replace(".bw", "", regex=False)
    res, lib = [], []
    for path in sys.argv[2:]:
        d, nrow = per_sample_means(path)
        d = d.merge(meta[["label", "genotype", "date"]], on="label", how="left")
        if d.genotype.isna().any():
            sys.exit(f"unmapped labels {d.label[d.genotype.isna()].tolist()}")
        d["matrix"] = path.split("/")[-1]
        lib.append(d)
        for col in ["window", "centre"]:
            c, m = d[d.genotype == "ctrl"], d[d.genotype == "mut"]
            pooled = np.log2(m[col].mean() / c[col].mean())
            dated = []
            for dt, g in d.groupby("date"):
                gc, gm = g[g.genotype == "ctrl"], g[g.genotype == "mut"]
                if len(gc) and len(gm):
                    dated.append((dt, np.log2(gm[col].mean() / gc[col].mean())))
            loo = []
            for i in d.index:
                dd = d.drop(i)
                loo.append(np.log2(dd[dd.genotype == "mut"][col].mean() / dd[dd.genotype == "ctrl"][col].mean()))
            res.append(dict(matrix=path.split("/")[-1], rows=nrow, region=col, n_ctrl=len(c), n_mut=len(m),
                            lab_pooled=pooled, lab_dated_mean=np.mean([x for _, x in dated]),
                            dated=";".join(f"{a}:{b:+.4f}" for a, b in dated),
                            loo_min=min(loo), loo_max=max(loo)))
    pd.DataFrame(res).to_csv(out, sep="\t", index=False, float_format="%.5f")
    pd.concat(lib).to_csv(out.replace(".tsv", "_libraries.tsv"), sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
