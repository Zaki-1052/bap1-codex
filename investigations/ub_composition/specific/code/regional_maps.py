# research/investigations/ub_composition/specific/code/regional_maps.py
"""Antibody-specificity check for the megabase-scale structure in quiet-chromatin mutant/control ratios.

For every adult library of H2AK119ub, H3K27ac, H3K27me1 and H3K4me3 available as fragment parquets,
count unique MAPQ>=30 fragment midpoints in quiet bins (label classes 0+1, excluding Math1-Cre artifact
regions and the lab blacklist 250123blacklist.bed) per 1 Mb genomic bin, plus the library's readable total.
Per mark and collection date: log2(pooled mutant share / pooled control share) per 1 Mb bin, minus the
mark's own quiet shift on that date (so each map is centred on its own block shift). Maps are averaged
over dates with equal weight and correlated with the H2AK119ub map. If an unrelated mark shows the same
map, the structure is generic (copy number, digestion, background) rather than H2AK119ub redistribution.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
MB = 1_000_000
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
FRAG = Path("/data2/codex/work/retained/fragments")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
EXCL = [Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"),
        Path("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")]
OUT = Path("/data2/codex/research/investigations/ub_composition/specific/results")
MARKS = ["H2AK119ubLate", "H3K27acLate", "H3K27me1Late", "H3K4me3"]


def masks():
    z = np.load(LABELS)
    quiet, readable = {}, {}
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        quiet[c] = (lab == 0) | (lab == 1)
        readable[c] = lab != 7
    for p in EXCL:
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2])
        for c, s, e in b.itertuples(index=False):
            if c in quiet:
                quiet[c][s // BIN:(e - 1) // BIN + 1] = False
    return quiet, readable


def count(srr, quiet, readable):
    t = pq.read_table(FRAG / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    rows, n_read = [], 0
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        b = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        b = np.minimum(b, quiet[c].size - 1)
        n_read += int(readable[c][b].sum())
        qb = b[quiet[c][b]]
        mb = np.bincount(qb * BIN // MB, minlength=quiet[c].size * BIN // MB + 1)
        rows.append(pd.DataFrame({"chrom": c, "mb": np.arange(mb.size), "n": mb}))
    df = pd.concat(rows)
    df["srr"] = srr
    return df, n_read


def main():
    quiet, readable = masks()
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta["mark"] = meta.public_name.str.extract(r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3)")[0]
    meta = meta[meta.mark.notna() & meta.run_accession.map(lambda s: (FRAG / f"{s}.parquet").exists())]
    meta["genotype"] = np.where(meta.public_name.str.contains("Mut"), "mut", "ctrl")
    with ThreadPoolExecutor(max_workers=4) as ex:
        res = list(ex.map(lambda s: count(s, quiet, readable), meta.run_accession))
    counts = pd.concat([r[0] for r in res])
    tot = pd.Series({s: r[1] for s, r in zip(meta.run_accession, res)}, name="readable")
    counts.to_csv("/data2/codex/work/scratch/opus/specific/regional_counts_1mb.tsv.gz", sep="\t", index=False)
    # quiet bp per Mb bin (for filtering)
    qbp = pd.concat([pd.DataFrame({"chrom": c, "mb": np.arange(quiet[c].size * BIN // MB + 1),
                                   "quiet_bp": np.bincount(np.flatnonzero(quiet[c]) * BIN // MB,
                                                           minlength=quiet[c].size * BIN // MB + 1) * BIN})
                     for c in CHROMS])
    maps = []
    for mark, mm in meta.groupby("mark"):
        for d, dd in mm.groupby("collection_date"):
            if set(dd.genotype) != {"mut", "ctrl"}:
                print(mark, d, "skipped: one genotype only", dd.public_name.tolist(), file=sys.stderr)
                continue
            g = {}
            for gt in ("mut", "ctrl"):
                ids = dd[dd.genotype == gt].run_accession
                c = counts[counts.srr.isin(ids)].groupby(["chrom", "mb"]).n.sum()
                g[gt] = (c, tot[ids].sum())
            df = pd.concat({"m": g["mut"][0], "c": g["ctrl"][0]}, axis=1).fillna(0)
            shift = np.log2((df.m.sum() / g["mut"][1]) / (df.c.sum() / g["ctrl"][1]))
            df["lr"] = np.log2(((df.m + 0.5) / g["mut"][1]) / ((df.c + 0.5) / g["ctrl"][1])) - shift
            df["mark"], df["date"] = mark, d
            df["n_mut_libs"], df["n_ctrl_libs"] = (dd.genotype == "mut").sum(), (dd.genotype == "ctrl").sum()
            maps.append(df.reset_index())
    maps = pd.concat(maps).merge(qbp, on=["chrom", "mb"])
    maps.to_csv(OUT / "regional_maps_1mb_by_date.tsv.gz", sep="\t", index=False)
    keep = maps[maps.quiet_bp >= 200_000]
    wide = keep.pivot_table(index=["chrom", "mb"], columns=["mark", "date"], values="lr")
    # reliability of each mark: correlation between dates (pairwise)
    rows = []
    for mark in MARKS:
        cols = [c for c in wide.columns if c[0] == mark]
        for i in range(len(cols)):
            for j in range(i + 1, len(cols)):
                x = wide[[cols[i], cols[j]]].dropna()
                rows.append(dict(kind="within_mark_between_dates", a=f"{cols[i][0]} {cols[i][1]}",
                                 b=f"{cols[j][0]} {cols[j][1]}", n_bins=len(x),
                                 pearson=x.corr().iloc[0, 1], spearman=x.corr(method="spearman").iloc[0, 1]))
    mean_map = keep.groupby(["chrom", "mb", "mark"]).lr.mean().unstack("mark")
    for mark in MARKS[1:]:
        x = mean_map[["H2AK119ubLate", mark]].dropna()
        rows.append(dict(kind="date_mean_vs_ub", a="H2AK119ubLate", b=mark, n_bins=len(x),
                         pearson=x.corr().iloc[0, 1], spearman=x.corr(method="spearman").iloc[0, 1]))
    # same-date cross-mark pairs (possible shared preparations)
    for col in wide.columns:
        if col[0] == "H2AK119ubLate":
            continue
        ub_same = ("H2AK119ubLate", col[1])
        if ub_same in wide.columns:
            x = wide[[ub_same, col]].dropna()
            rows.append(dict(kind="same_date_vs_ub", a=f"H2AK119ubLate {col[1]}", b=f"{col[0]} {col[1]}",
                             n_bins=len(x), pearson=x.corr().iloc[0, 1], spearman=x.corr(method="spearman").iloc[0, 1]))
    pd.DataFrame(rows).to_csv(OUT / "regional_maps_correlations.tsv", sep="\t", index=False)
    mean_map.to_csv(OUT / "regional_maps_1mb_mean.tsv.gz", sep="\t")
    print(pd.DataFrame(rows).round(3).to_string())


if __name__ == "__main__":
    main()
