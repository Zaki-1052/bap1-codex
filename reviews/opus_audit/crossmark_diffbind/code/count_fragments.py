# research/reviews/opus_audit/crossmark_diffbind/code/count_fragments.py
# Recount adult H3K27me3, H3K27ac and ATAC fragments in the two control peak sets used by the
# lab's cross-mark DiffBind runs (DPA/in_K27ac, DPA/in_K27me3), plus genome-wide 15 kb bins.
#
# Counting mimics DiffBind 3 defaults where the realigned inputs allow it:
#   * an interval reported by DiffBind as [start, end] (1-based closed, start = BED start) is
#     0-based half-open [start - 1, end);
#   * a fragment counts if its outer span overlaps the interval by >= 1 bp (DiffBind's
#     summarizeOverlaps counts read pairs whose *reads* overlap; full-span overlap differs only
#     when both mates miss a small interval);
#   * duplicates kept (bRemoveDuplicates = FALSE); mapping quality >= 15 (mapQCth = 15), using
#     the smaller MAPQ of the two mates.
# Inputs are autosomal proper pairs only (the retained parquets hold chr1-19).
# Output: results/counts_<peakset>.tsv.gz (one column per library), results/library_sizes.tsv,
#         scratch bins_15kb.tsv.gz.
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "results"
SCRATCH = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")
DPA = Path("/data2/rs_256/workdir/DPA/consensus_peaksets")
PEAKSETS = {
    "inK27ac": DPA / "220310index25H3K27acLatePeakRegions_subtracted.bed",
    "inK27me3": DPA / "220310index29H3K27me3LatePeakRegions_subtracted.bed",
}
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
ATAC_BAM = Path("/data2/codex/research/investigations/fragments/results/ATAC_bam.tsv")
FRAG = Path("/data2/codex/work/retained/fragments")            # adult H3K27ac (public realigned)
ME3 = Path("/data2/codex/work/retained/polycomb/fragments")     # adult H3K27me3 (all 8 runs)
ATAC = Path("/data2/codex/work/retained/fragments/original")    # ATAC from the lab BAMs
REC_AC = Path("/data2/codex/research/investigations/fragments/results")   # SRR*_complete.json
REC_ME3 = Path("/data2/codex/research/investigations/polycomb/results")   # SRR*_aligned.json
AUTOS = [f"chr{i}" for i in range(1, 20)]
BIN = 15000
MAPQ_MIN = 15
# mm10 autosome lengths (UCSC)
LEN = dict(zip(AUTOS, [195471971, 182113224, 160039680, 156508116, 151834684, 149736546, 145441459,
                       129401921, 124595110, 130694993, 122082543, 120129022, 120421639, 124902244,
                       104043685, 98207768, 94987271, 90702639, 61431566]))


def libraries() -> pd.DataFrame:
    m = pd.read_csv(META, sep="\t")
    rows = []
    for _, r in m.iterrows():
        name = r.public_name
        if name.startswith("H3K27acLate"):
            rows.append(dict(sample=name, mark="H3K27ac", accession=r.run_accession,
                             path=FRAG / f"{r.run_accession}.parquet",
                             record=REC_AC / f"{r.run_accession}_complete.json"))
        elif name.startswith("H3K27me3Late"):
            rows.append(dict(sample=name, mark="H3K27me3", accession=r.run_accession,
                             path=ME3 / f"{r.run_accession}.parquet",
                             record=REC_ME3 / f"{r.run_accession}_aligned.json"))
        else:
            continue
        rows[-1].update(genotype="mut" if "Mut" in name else "ctrl", date=r.collection_date, sex=r.sex)
    a = pd.read_csv(ATAC_BAM, sep="\t")
    for _, r in a.iterrows():
        mr = m.loc[m.run_accession == r.accession].iloc[0]
        rows.append(dict(sample=r["name"], mark="ATAC", accession=r.accession,
                         path=ATAC / f"{r['name']}.parquet", record=None,
                         genotype="mut" if "mut" in r["name"] else "ctrl",
                         date=mr.collection_date, sex=mr.sex,
                         all_pairs=r.all_pairs, proper=r.proper, autosomes=r.autosomes))
    lib = pd.DataFrame(rows)
    for i, r in lib.iterrows():
        if r.record is not None:
            j = json.loads(Path(r.record).read_text())
            for k in ("all_pairs", "proper", "autosomes", "sex_x", "sex_y"):
                lib.loc[i, k] = j[k]
    for p in lib.path:
        if not Path(p).exists():
            raise FileNotFoundError(p)
    n = lib.groupby(["mark", "genotype"]).size().to_dict()
    expect = {("ATAC", "ctrl"): 6, ("ATAC", "mut"): 6, ("H3K27ac", "ctrl"): 5, ("H3K27ac", "mut"): 5,
              ("H3K27me3", "ctrl"): 4, ("H3K27me3", "mut"): 4}
    if n != expect:
        raise RuntimeError(f"unexpected library counts {n}")
    return lib


def read_peaks(path: Path) -> pd.DataFrame:
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    b["peak_id"] = b.chrom + ":" + b.start.astype(str) + "-" + b.end.astype(str)
    if b.peak_id.duplicated().any():
        raise RuntimeError(f"duplicate peaks in {path}")
    return b


def count_library(path: Path, peaksets: dict, mapq_min: int):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    total_all = len(t)
    t = t[t.mapq >= mapq_min]
    out = {k: np.zeros(len(v), dtype=np.int64) for k, v in peaksets.items()}
    bins = []
    for ci, chrom in enumerate(AUTOS, start=1):
        g = t[t.ch == ci]
        left = np.sort(g.left.values.astype(np.int64))
        end = np.sort(g.left.values.astype(np.int64) + g.span.values.astype(np.int64))
        for k, pk in peaksets.items():
            sel = np.flatnonzero(pk.chrom.values == chrom)
            if len(sel) == 0:
                continue
            s0 = pk.start.values[sel] - 1           # DiffBind interval [start, end] 1-based closed
            e0 = pk.end.values[sel]
            out[k][sel] = np.searchsorted(left, e0, side="left") - np.searchsorted(end, s0, side="right")
        mids = (g.left.values.astype(np.int64) + g.span.values.astype(np.int64) // 2)
        nb = LEN[chrom] // BIN + 1
        bins.append(np.bincount(mids // BIN, minlength=nb)[:nb])
    return out, np.concatenate(bins), total_all, len(t)


def main():
    t0 = time.time()
    lib = libraries()
    peaks = {k: read_peaks(p) for k, p in PEAKSETS.items()}
    auto_peaks = {k: v[v.chrom.isin(AUTOS)].reset_index(drop=True) for k, v in peaks.items()}
    mats = {k: {} for k in peaks}
    mats_q0 = {k: {} for k in peaks}
    bins = {}
    for i, r in lib.iterrows():
        c, b, n_all, n_q = count_library(Path(r.path), auto_peaks, MAPQ_MIN)
        c0, _, _, _ = count_library(Path(r.path), auto_peaks, 0)
        for k in peaks:
            mats[k][r["sample"]] = c[k]
            mats_q0[k][r["sample"]] = c0[k]
        bins[r["sample"]] = b
        lib.loc[i, "frag_autosomal_all"] = n_all
        lib.loc[i, "frag_autosomal_q15"] = n_q
        for k in peaks:
            lib.loc[i, f"in_{k}_q15"] = int(c[k].sum())
        print(f"{time.time()-t0:7.1f}s {r['sample']}: {n_all} autosomal, {n_q} MAPQ>=15; "
              + ", ".join(f"{k} {int(c[k].sum())}" for k in peaks), flush=True)
    for k in peaks:
        df = pd.concat([auto_peaks[k][["peak_id", "chrom", "start", "end"]], pd.DataFrame(mats[k])], axis=1)
        df.to_csv(OUT / f"counts_{k}.tsv.gz", sep="\t", index=False)
        df0 = pd.concat([auto_peaks[k][["peak_id", "chrom", "start", "end"]], pd.DataFrame(mats_q0[k])], axis=1)
        df0.to_csv(SCRATCH / f"counts_{k}_mapq0.tsv.gz", sep="\t", index=False)
    pd.DataFrame(bins).to_csv(SCRATCH / "bins_15kb.tsv.gz", sep="\t", index=False)
    lib.drop(columns=["record"]).to_csv(OUT / "library_sizes.tsv", sep="\t", index=False)
    print(f"done in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    sys.exit(main())
