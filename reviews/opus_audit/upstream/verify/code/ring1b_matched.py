# research/reviews/opus_audit/upstream/verify/code/ring1b_matched.py
"""Verifier check V5 (UP1 sub-claim): O3 RING1B matched me3_only - quiet, half-pair vs full-pair files.

My own implementation of the definitions in compartment_axis.py + compartment_matched.py docstrings
(neither module is imported):
  cell       control-defined class (labels_50bp.npz; quiet_inter+quiet_genic -> quiet) x adult control PC1
             quintile (pd.qcut of pc1_bins.parquet adult_ctrl over chr1-19 25 kb bins, painted onto the
             50 bp bins it covers) x distance from bin centre to nearest merged control H3K27ac edge
             (strata 0 | 1-4999 | 5000-19999 | 20000-99999 | 100000-499999 | >=500000 bp)
  library    unique (ch,left,span) MAPQ>=30 fragments; midpoint bin; only readable bins with a PC1 quintile
  l          log2((n + 0.5) / library total over those cells); cells with n = 0 are absent
  unit       same-run pair: run_pair((idx+1)//2); effect = l_mut - l_ctrl per cell (cell present in both)
  contrast   per unit, territory-weighted mean over (pcq, dist) cells of eff[me3_only] - eff[quiet],
             weight = number of me3_only 50 bp bins in the cell; reported mean over the 4 units
Anchor: the half-pair files must reproduce archived matched_contrasts.tsv (ring1b, me3_only, all = -0.42414).
Usage: python -B ring1b_matched.py OUTPREFIX
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
HALF = Path("/data2/codex/work/retained/opus/fragments")
FULL = Path("/data2/codex/work/scratch/opus_audit/upstream_verify/frag")
ARCH = "/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv"
CHR = [f"chr{i}" for i in range(1, 20)]
EDGES = [1, 5000, 20000, 100000, 500000]


def distance(chrom, nb, ac):
    iv = ac[ac.chrom == chrom].sort_values(["start", "end"])
    merged = []
    for s, e in zip(iv.start, iv.end):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    m = np.array(merged, dtype=np.int64)
    cen = np.arange(nb, dtype=np.int64) * 50 + 25
    edges = np.sort(np.concatenate([m[:, 0], m[:, 1]]))
    k = np.searchsorted(edges, cen)
    big = np.int64(10**12)
    left = np.where(k > 0, cen - edges[np.clip(k - 1, 0, edges.size - 1)], big)
    right = np.where(k < edges.size, edges[np.clip(k, 0, edges.size - 1)] - cen, big)
    d = np.minimum(left, right)
    j = np.searchsorted(m[:, 0], cen, side="right") - 1
    d[(j >= 0) & (cen < m[np.clip(j, 0, len(m) - 1), 1])] = 0
    return np.digitize(d, EDGES, right=False).astype(np.uint8)


def annotations():
    z = np.load(LAB)
    pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
    pc = pc[pc.chrom.isin(CHR)].copy()
    pc["q"] = pd.qcut(pc.adult_ctrl, 5, labels=False)
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    ann = {}
    for c in CHR:
        L = z[f"lab_{c}"].copy()
        L[L == 1] = 0  # quiet_genic -> quiet
        q = np.full(L.size, 255, dtype=np.uint8)
        sub = pc[pc.chrom == c]
        for s, e, qq in zip(sub.start.to_numpy(), sub.end.to_numpy(), sub.q.to_numpy()):
            q[s // 50:e // 50] = qq
        ann[c] = (L, q, distance(c, L.size, ac))
    return ann


def cell_counts(path, ann):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    arr = np.zeros((8, 256, 6), dtype=np.int64)
    for ci, c in enumerate(CHR, start=1):
        s = t[t.ch == ci]
        L, q, d = ann[c]
        b = np.minimum((s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // 50, L.size - 1)
        np.add.at(arr, (L[b], q[b], d[b]), 1)
    arr[7] = 0          # unreadable
    arr[:, 255, :] = 0  # no PC1 quintile
    return arr


def contrast(arrs, libs, terr, focal=6, quiet=0):
    out = []
    for unit, g in libs.groupby("unit"):
        a = {r.genotype: arrs[r["name"]] for _, r in g.iterrows()}
        l = {k: np.where(v > 0, np.log2((v + 0.5) / v.sum()), np.nan) for k, v in a.items()}
        eff = l["mut"] - l["ctrl"]
        d = eff[focal] - eff[quiet]          # shape (256, 6)
        w = terr[focal].astype(float)
        ok = ~np.isnan(d) & (w > 0)
        ok[255, :] = False
        out.append({"unit": unit, "contrast": float(np.sum(d[ok] * w[ok]) / np.sum(w[ok])),
                    "cells": int(ok.sum())})
    return pd.DataFrame(out)


def main(prefix):
    ann = annotations()
    terr = np.zeros((8, 256, 6), dtype=np.int64)
    for c in CHR:
        L, q, d = ann[c]
        np.add.at(terr, (L, q, d), 1)
    rows = []
    for f in sorted(HALF.glob("RING1B_*.parquet")):
        _, run, idx, g = f.stem.split("_")
        rows.append({"name": f.stem, "unit": f"{run}_pair{(int(idx) + 1) // 2}", "genotype": g})
    libs = pd.DataFrame(rows)
    if len(libs) != 8:
        raise SystemExit("expected 8 RING1B libraries")
    res = []
    for kind, base in [("half", HALF), ("full", FULL)]:
        arrs = {n: cell_counts(base / f"{n}.parquet", ann) for n in libs.name}
        for n, a in arrs.items():
            print(kind, n, int(a.sum()), file=sys.stderr, flush=True)
        for focal, fname in [(6, "me3_only"), (4, "active")]:
            u = contrast(arrs, libs, terr, focal=focal)
            u["kind"], u["focal"] = kind, fname
            res.append(u)
    R = pd.concat(res)
    R.to_csv(prefix + "units.tsv", sep="\t", index=False)
    S = R.groupby(["focal", "kind"]).contrast.agg(["mean", "min", "max", lambda x: int((x < 0).sum())])
    S.columns = ["mean", "min", "max", "n_neg"]
    S.to_csv(prefix + "summary.tsv", sep="\t")
    print(R.to_string(index=False))
    print(S.round(4).to_string())
    a = pd.read_csv(ARCH, sep="\t")
    a = a[(a.mark == "ring1b") & (a.pc == "all") & a.focal.isin(["me3_only", "active"])]
    print("archived:")
    print(a[["focal", "pc", "mean", "min", "max", "n_neg"]].to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
