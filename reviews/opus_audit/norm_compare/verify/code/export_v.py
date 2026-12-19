# research/reviews/opus_audit/norm_compare/verify/code/export_v.py
"""Export verify counts for R (edgeR TMM and QL calls) and compute lab-track totals independently.

For each adult mark writes, under the verify scratch folder:
  <mark>_peaks.tsv.gz   consensus-peak midpoint counts (peaks x libraries)
  <mark>_bins10k.tsv.gz readable (>=50%) 10 kb bin counts (bins x libraries)
  <mark>_libs.tsv       name, unit, genotype, N, a_M2a_tracks (my track totals), a_M6a (my far-unmarked mask)
Track total = sum of per-50 bp-bin track values over readable autosomal bins (lab != unreadable),
computed bp-weighted from the bigWig intervals and divided by 50.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

CNT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/counts")
OUT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in")
LIBS = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", dtype=str)
LAB = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
TR = Path("/data/rs_256/genomewide_plots")
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50


def track_total(path):
    bw = pyBigWig.open(str(path))
    tot = 0.0
    for c in CHROMS:
        lab = LAB[f"lab_{c}"]
        n = lab.size
        iv = bw.intervals(c)
        if not iv:
            continue
        a = np.asarray(iv, dtype=float)
        st, en, val = a[:, 0], a[:, 1], a[:, 2]
        cum = np.concatenate([[0.0], np.cumsum(val * (en - st))])
        p = np.arange(n + 1, dtype=float) * BIN
        j = np.searchsorted(en, p, side="right")
        jj = np.minimum(j, st.size - 1)
        F = cum[j] + np.where((j < st.size) & (st[jj] < p), val[jj] * (p - st[jj]), 0.0)
        v = np.diff(F) / BIN
        tot += float(v[lab != 7].sum())
    return tot


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
        sub = LIBS[(LIBS.system == "adult") & (LIBS.mark == mark)].reset_index(drop=True)
        d = [np.load(CNT / f"{n}.npz") for n in sub.name]
        sub["genotype"] = ["mut" if "Mut" in n else "ctrl" for n in sub.name]
        sub["N"] = [int(x["N"]) for x in d]
        sub["a_M6a"] = [-np.log2(int(x["far100"]) / int(x["N"])) for x in d]
        tt = []
        for n in sub.name:
            g = "Mut" if "Mut" in n else "Ctrl"
            i = n[-1]
            f = TR / (f"{mark}{g}{i}.bw" if mark != "H3K27me3" else f"H3K27me3{g.lower()}{i}.bw")
            tt.append(track_total(f))
            rows.append(dict(mark=mark, name=n, track=f.name, track_total=tt[-1]))
            print(mark, n, f.name, tt[-1], flush=True)
        sub["a_M2a_tracks"] = np.log2(tt)
        sub[["name", "unit", "genotype", "N", "a_M2a_tracks", "a_M6a"]].to_csv(OUT / f"{mark}_libs.tsv", sep="\t", index=False)
        pk = np.vstack([x["peaks"] for x in d]).T
        pd.DataFrame(pk, columns=sub.name).to_csv(OUT / f"{mark}_peaks.tsv.gz", sep="\t", index=False)
        rf = d[0]["rf10k"]
        B = np.vstack([x["b10k"] for x in d]).T[rf >= 0.5]
        pd.DataFrame(B, columns=sub.name).to_csv(OUT / f"{mark}_bins10k.tsv.gz", sep="\t", index=False)
    pd.DataFrame(rows).to_csv("/data2/codex/research/reviews/opus_audit/norm_compare/verify/results/track_totals.tsv",
                              sep="\t", index=False)


if __name__ == "__main__":
    main()
