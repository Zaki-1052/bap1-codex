# research/investigations/ub_composition/sensitivity/code/labels_extra.py
"""Extra per-50 bp-bin annotations for the H2AK119ub composition sensitivity study.

Writes, per autosome, three uint8 arrays on the same 50 bp grid as labels_50bp.npz:

  tierN_chrN  expression tier of the vM25 gene span(s) covering the bin, from adult CONTROL nuclear RNA
              (mean of the 7 control columns of salmon_adult_adjusted_normalized_counts.tsv)
  tierT_chrN  same, ranked on control mean gene TPM (sum of transcript TPM from salmon quant.sf;
              a length-normalised sensitivity, because normalised counts scale with transcript length)
  dac_chrN    distance class of the bin to the nearest control H3K27ac consensus peak

Tier codes (per gene, then per bin = maximum over overlapping genes, i.e. a bin covered by an expressed
gene and a silent gene is called expressed):
  0 no vM25 gene span   1 vM25 gene with no vM10 match (symbol + chromosome)
  2 matched, filtered out of the DESeq2 model (not in the normalised-count table: low/undetected)
  3 bottom tertile      4 middle tertile      5 top tertile     (tertiles over matched, in-model genes)

Distance codes: 0 bin overlaps a peak; outside peaks, distance from bin centre to nearest peak edge
  1 (0,0.5] kb  2 (0.5,1]  3 (1,2]  4 (2,5]  5 (5,10]  6 (10,20]  7 (20,50]  8 (50,100]  9 (100,200]
  10 (200,500]  11 >500 kb (or no peak on chromosome). (First version stopped at 8 = >50 kb; the far bin
  was split after review because it carried most of the weight in the distance-matched comparisons.)
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LAB_FAI = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai")
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
AC = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
RNA_DIR = Path("/data2/codex/research/investigations/rna/tables")
RNA_GENES = RNA_DIR / "salmon_adult_adjusted_genes.tsv"
RNA_NORM = RNA_DIR / "salmon_adult_adjusted_normalized_counts.tsv"
TX2GENE = RNA_DIR / "gencode_vM10_transcript_gene.tsv"
SALMON = Path("/data2/codex/work/retained/rna/public_salmon")
# adult controls RNAseqLateCtrl1..7 (public_rnaseq_samples.tsv, stage adult, group ctrl)
CTRL = ["SRR37101610", "SRR37101609", "SRR37101593", "SRR37101582", "SRR37101571", "SRR37101560", "SRR37101549"]
DIST_EDGES = np.array([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000])  # bp
NDIST = len(DIST_EDGES) + 2  # in-peak class + one class per interval + open-ended far class


def gene_table():
    bed = pd.read_csv(GENES, sep="\t", dtype={"Chromosome": str})
    bed = bed.rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end", "Name": "name"})
    bed["chrom"] = "chr" + bed.chrom
    bed = bed[bed.chrom.isin(CHROMS)].reset_index(drop=True)
    g = pd.read_csv(RNA_GENES, sep="\t", usecols=["gene_id", "gene_symbol", "chrom", "start", "end", "biotype", "in_model"])
    norm = pd.read_csv(RNA_NORM, sep="\t")
    missing = [c for c in CTRL if c not in norm.columns]
    if missing:
        raise SystemExit(f"control columns missing from normalised counts: {missing}")
    norm["ctrl_norm"] = norm[CTRL].mean(axis=1)
    # length-normalised control expression from salmon transcript TPM
    tx = pd.read_csv(TX2GENE, sep="\t")
    tpm = []
    for s in CTRL:
        q = pd.read_csv(SALMON / s / "quant.sf", sep="\t", usecols=["Name", "TPM"])
        q = q.merge(tx[["transcript_id", "gene_id"]], left_on="Name", right_on="transcript_id", how="left")
        if q.gene_id.isna().any():
            raise SystemExit(f"{s}: {int(q.gene_id.isna().sum())} transcripts without a gene mapping")
        tpm.append(q.groupby("gene_id").TPM.sum().rename(s))
    tpm = pd.concat(tpm, axis=1)
    g = g.merge(norm[["gene_id", "ctrl_norm"]], on="gene_id", how="left")
    g = g.merge(tpm.mean(axis=1).rename("ctrl_tpm"), left_on="gene_id", right_index=True, how="left")
    if (g.in_model != g.ctrl_norm.notna()).any():
        raise SystemExit("in_model flag disagrees with presence in the normalised-count table")
    # join vM25 BED genes to vM10 rows by symbol + chromosome, prefer the largest span overlap
    cand = bed.reset_index().merge(g, left_on=["name", "chrom"], right_on=["gene_symbol", "chrom"], how="left",
                                   suffixes=("", "_v10"))
    cand["ovl"] = (np.minimum(cand.end, cand.end_v10) - np.maximum(cand.start, cand.start_v10)).clip(lower=0)
    cand = cand.sort_values(["index", "ovl"], ascending=[True, False]).drop_duplicates("index")
    cand["match"] = np.where(cand.gene_id.isna(), "unmatched", np.where(cand.ovl > 0, "symbol_chrom_overlap",
                                                                        "symbol_chrom_no_overlap"))
    out = cand[["index", "chrom", "start", "end", "name", "match", "gene_id", "biotype", "in_model", "ctrl_norm", "ctrl_tpm"]]
    out = out.sort_values("index").drop(columns="index").reset_index(drop=True)
    inm = out.in_model.fillna(False).astype(bool)
    for col, tcol in [("ctrl_norm", "tierN"), ("ctrl_tpm", "tierT")]:
        t = np.where(out.match == "unmatched", 1, 2).astype(np.uint8)
        v = out.loc[inm, col]
        q1, q2 = np.quantile(v, [1 / 3, 2 / 3])
        tt = np.where(v <= q1, 3, np.where(v <= q2, 4, 5))
        t[inm.to_numpy()] = tt
        out[tcol] = t
        print(f"{tcol}: tertile cut points on {col} = {q1:.3f}, {q2:.3f} over {int(inm.sum())} in-model genes",
              file=sys.stderr)
    return out


def paint_max(arr, starts, ends, value):
    b0 = starts // BIN
    b1 = (ends - 1) // BIN + 1
    diff = np.zeros(arr.size + 1, dtype=np.int32)
    np.add.at(diff, b0, 1)
    np.add.at(diff, np.minimum(b1, arr.size), -1)
    cover = np.cumsum(diff[:-1]) > 0
    np.maximum(arr, np.where(cover, value, 0).astype(np.uint8), out=arr)


def distance_classes(nb, peaks):
    """Distance class per bin to the nearest interval in peaks (DataFrame start, end on one chromosome)."""
    dac = np.full(nb, NDIST - 1, dtype=np.uint8)
    if len(peaks) == 0:
        return dac
    p = peaks.sort_values("start")
    # merge overlapping or touching peaks
    s, e = p.start.to_numpy(np.int64), p.end.to_numpy(np.int64)
    run_end = np.maximum.accumulate(e)
    new = np.concatenate([[True], s[1:] > run_end[:-1]])
    grp = np.cumsum(new) - 1
    ms = np.minimum.reduceat(s, np.flatnonzero(new))
    me = np.maximum.reduceat(e, np.flatnonzero(new))
    assert len(ms) == grp[-1] + 1
    inpk = np.zeros(nb, dtype=bool)
    b0 = ms // BIN
    b1 = np.minimum((me - 1) // BIN + 1, nb)
    diff = np.zeros(nb + 1, dtype=np.int32)
    np.add.at(diff, b0, 1)
    np.add.at(diff, b1, -1)
    inpk = np.cumsum(diff[:-1]) > 0
    centre = np.arange(nb, dtype=np.int64) * BIN + BIN // 2
    j = np.searchsorted(ms, centre, side="right")  # index of first peak starting right of centre
    left_d = np.where(j > 0, centre - me[np.maximum(j - 1, 0)], np.iinfo(np.int64).max)
    right_d = np.where(j < len(ms), ms[np.minimum(j, len(ms) - 1)] - centre, np.iinfo(np.int64).max)
    left_d = np.where(left_d < 0, 0, left_d)  # centre inside the previous merged peak
    d = np.minimum(left_d, right_d)
    cls = 1 + np.searchsorted(DIST_EDGES, d, side="left")  # (0,500] -> 1 ... >500000 -> NDIST-1
    dac[:] = np.minimum(cls, NDIST - 1)
    dac[inpk] = 0
    return dac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--genes_out", required=True)
    a = ap.parse_args()
    sizes = pd.read_csv(LAB_FAI, sep="\t", header=None, index_col=0)[1].to_dict()
    genes = gene_table()
    genes.to_csv(a.genes_out, sep="\t", index=False)
    print(genes.match.value_counts().to_dict(), file=sys.stderr)
    print("tierN", genes.tierN.value_counts().sort_index().to_dict(), "tierT", genes.tierT.value_counts().sort_index().to_dict(),
          file=sys.stderr)
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    arrays = {}
    for chrom in CHROMS:
        nb = (sizes[chrom] + BIN - 1) // BIN
        sub = genes[genes.chrom == chrom]
        for tcol in ["tierN", "tierT"]:
            t = np.zeros(nb, dtype=np.uint8)
            for val in sorted(sub[tcol].unique()):
                ss = sub[sub[tcol] == val]
                paint_max(t, ss.start.to_numpy(np.int64), ss.end.to_numpy(np.int64), val)
            arrays[f"{tcol}_{chrom}"] = t
        arrays[f"dac_{chrom}"] = distance_classes(nb, ac[ac.chrom == chrom])
        print(chrom, "dac", np.bincount(arrays[f"dac_{chrom}"], minlength=NDIST).tolist(),
              "tierN", np.bincount(arrays[f"tierN_{chrom}"], minlength=6).tolist(), file=sys.stderr, flush=True)
    np.savez_compressed(a.out, **arrays)


if __name__ == "__main__":
    main()
