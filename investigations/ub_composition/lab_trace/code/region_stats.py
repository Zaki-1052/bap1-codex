# research/investigations/ub_composition/lab_trace/code/region_stats.py
"""Reimplementation (not the lab's code) of the Figure 1J / 1M quantities on two scales.

Region sets (all autosomal rows; overlapping UCSC transcripts collapsed to unique coordinates):
  me3late  DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed (15,788 rows)
  me3ctrl  Func_annotation_v2/.../Epi/K27me3_ctrl.bed (control consensus H3K27me3)
  pcgenes  genomewide_plots/UCSC-protein_coding_genes.bed (the gene list used for Figure 1N heatmaps)
Signal per region = sum of 50 bp bin values over bins the region overlaps (trace_rnorm.py).
Scales:
  rnorm      the plotted lab tracks (the lab's percentile scale)
  depth_all  fragment coverage / all autosomal fragments (x 1e6)
  depth_q30u fragment coverage / unique MAPQ>=30 autosomal fragments (x 1e6)
Per region: log2(mean mut / mean ctrl), 6 v 6, regions with both means > 0.
Ratio of sums: log2(sum over regions, mut / ctrl), 6 v 6 and within date (mean over dates).
Writes region_stats.tsv and limma input matrices (region_matrix_<set>_<scale>.tsv.gz).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

COUNTS = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
CTRL, MUT = LIBS[:6], LIBS[6:]


def load(res, s, t, m):
    d = pd.read_csv(res / f"region_sums_{s}_{t}.tsv.gz", sep="\t")
    d = d.drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)
    if t == "frag_all":
        d[LIBS] = d[LIBS] / (m.loc[LIBS, "n_all"].to_numpy() / 1e6)
    elif t == "frag_q30u":
        d[LIBS] = d[LIBS] / (m.loc[LIBS, "n_unique"].to_numpy() / 1e6)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", required=True)
    a = ap.parse_args()
    res = Path(a.res)
    c = pd.read_csv(COUNTS, sep="\t", dtype={"date": str})
    c["lib"] = c.public_name.str.replace("H2AK119ubLate", "", regex=False)
    m = c.set_index("lib")
    rows = []
    for s in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
        for t, name in [("rnorm", "rnorm"), ("frag_all", "depth_all"), ("frag_q30u", "depth_q30u")]:
            d = load(res, s, t, m)
            mc, mm = d[CTRL].mean(axis=1), d[MUT].mean(axis=1)
            ok = (mc > 0) & (mm > 0)
            lfc = np.log2(mm[ok] / mc[ok])
            sums = d[LIBS].sum()
            per_date = []
            for dt, libs in m.loc[LIBS].groupby("date").groups.items():
                mu = [l for l in libs if l.startswith("Mut")]
                ct = [l for l in libs if l.startswith("Ctrl")]
                per_date.append(np.log2(sums[mu]).mean() - np.log2(sums[ct]).mean())
            rows.append({"set": s, "scale": name, "n_regions": len(d), "n_tested": int(ok.sum()),
                         "median_lfc": lfc.median(), "mean_lfc": lfc.mean(), "frac_negative": float((lfc < 0).mean()),
                         "ratio_of_sums_6v6": float(np.log2(sums[MUT].mean() / sums[CTRL].mean())),
                         "ratio_of_sums_mean_over_dates": float(np.mean(per_date)),
                         "ratio_of_sums_per_date": ";".join(f"{x:.3f}" for x in per_date)})
            d.to_csv(res / f"region_matrix_{s}_{name}.tsv.gz", sep="\t", index=False)
    out = pd.DataFrame(rows)
    out.to_csv(res / "region_stats.tsv", sep="\t", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
