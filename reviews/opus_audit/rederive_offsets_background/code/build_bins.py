# research/reviews/opus_audit/rederive_offsets_background/code/build_bins.py
"""Blind re-derivation (audit unit rederive_offsets_background).

Builds, independently of Opus code, the 50 bp autosomal bin grid used by every
later step:
  * readable mask from the laboratory hard-masked mm10 FASTA
    (bin readable if >= 50% of its bases are not N and it does not touch an
    assembly gap from the lab gap BED);
  * seven control-defined classes by any-overlap bin painting of the adult
    control consensus peaks (K27me3_ctrl, K27ac_ctrl, K4me3_ctrl, ATAC_ctrl,
    K119ub_ctrl or K119ub_ctrl_v3):
        1 me3_only   M and not A
        2 bivalent   M and A
        3 active     A and not M
        4 ub_other   Ub and not (M or A)
        5 flank      within --flank bp of any of the above (bin painting of the
                     padded union) and not in the union
        6 quiet_genic  inside a GENCODE vM25 gene span (biomodal genes BED)
        7 quiet_inter  everything else readable
        0 unreadable
  * Hox cluster regions (two definitions, see README).

Writes one compressed npz to the scratch folder and a territory table.
"""
import argparse
import json
import sys
import time
import gzip

import numpy as np
import pandas as pd
import pysam

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
FASTA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
GAPS = "/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed"
GENES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def read_bed(path, prefix_chr=True):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#",
                     names=["chrom", "start", "end"], dtype={0: str})
    if not prefix_chr:
        df["chrom"] = "chr" + df["chrom"].astype(str)
    df = df[df.chrom.isin(CHROMS)].copy()
    if (df.end <= df.start).any():
        raise ValueError(f"non-positive interval in {path}")
    return df


def paint(nbins, starts, ends):
    """Boolean bin mask: True for every 50 bp bin touched by [start, end)."""
    m = np.zeros(nbins + 1, dtype=np.int32)
    s = np.clip(starts // BIN, 0, nbins)
    e = np.clip((ends - 1) // BIN + 1, 0, nbins)
    np.add.at(m, s, 1)
    np.add.at(m, e, -1)
    return np.cumsum(m[:-1]) > 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ub", default="K119ub_ctrl.bed")
    ap.add_argument("--flank", type=int, default=5000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--territory", required=True)
    a = ap.parse_args()
    log(f"args {vars(a)}")

    M = read_bed(f"{EPI}/K27me3_ctrl.bed")
    A = pd.concat([read_bed(f"{EPI}/{f}") for f in ("K27ac_ctrl.bed", "K4me3_ctrl.bed", "ATAC_ctrl.bed")])
    U = read_bed(f"{EPI}/{a.ub}")
    gaps = read_bed(GAPS)
    genes = pd.read_csv(GENES, sep="\t")
    genes = genes.rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"})
    genes["chrom"] = "chr" + genes["chrom"].astype(str)
    genes = genes[genes.chrom.isin(CHROMS)]

    # Hox clusters. Primary: per cluster min(start) - 10 kb to max(end) + 10 kb over
    # protein-coding-style names Hox[a-d]<digits>. Alternative: union of each gene +/- 10 kb.
    hox = genes[genes.Name.str.match(r"^Hox[abcd]\d+$")].copy()
    hox["cluster"] = hox.Name.str[3]
    hox_span = hox.groupby("cluster").agg(chrom=("chrom", "first"), start=("start", "min"),
                                         end=("end", "max"), n_genes=("Name", "size"),
                                         genes=("Name", lambda x: ",".join(sorted(x))))
    if (hox.groupby("cluster").chrom.nunique() != 1).any():
        raise ValueError("Hox cluster on several chromosomes")
    hox_span["start10"] = hox_span.start - 10000
    hox_span["end10"] = hox_span.end + 10000
    log("Hox clusters:\n" + hox_span.to_string())

    fa = pysam.FastaFile(FASTA)
    out = {}
    terr = []
    for ci, c in enumerate(CHROMS, start=1):
        L = fa.get_reference_length(c)
        nb = (L + BIN - 1) // BIN
        seq = np.frombuffer(fa.fetch(c).encode("ascii"), dtype=np.uint8)
        if seq.size != L:
            raise ValueError(f"{c}: fetched {seq.size} != {L}")
        isn = (seq == ord("N")) | (seq == ord("n"))
        pad = nb * BIN - L
        nonN = np.add.reduceat((~isn).astype(np.int32), np.arange(0, L, BIN))
        blen = np.full(nb, BIN, dtype=np.int32)
        blen[-1] = BIN - pad
        g = gaps[gaps.chrom == c]
        gapbin = paint(nb, g.start.values, g.end.values)
        readable = (nonN * 2 >= blen) & ~gapbin

        m = paint(nb, *[x.values for x in (M[M.chrom == c].start, M[M.chrom == c].end)])
        aa = paint(nb, A[A.chrom == c].start.values, A[A.chrom == c].end.values)
        u = paint(nb, U[U.chrom == c].start.values, U[U.chrom == c].end.values)
        union = m | aa | u
        allint = pd.concat([M[M.chrom == c], A[A.chrom == c], U[U.chrom == c]])
        padded = paint(nb, np.maximum(allint.start.values - a.flank, 0), allint.end.values + a.flank)
        gg = genes[genes.chrom == c]
        genic = paint(nb, np.maximum(gg.start.values, 0), gg.end.values)

        cls = np.full(nb, 7, dtype=np.uint8)
        cls[genic] = 6
        cls[padded & ~union] = 5
        cls[u & ~m & ~aa] = 4
        cls[aa & ~m] = 3
        cls[m & aa] = 2
        cls[m & ~aa] = 1
        cls[~readable] = 0

        hx_span = np.zeros(nb, dtype=np.uint8)
        hx_gene = np.zeros(nb, dtype=np.uint8)
        for k, (cl, row) in enumerate(hox_span.iterrows(), start=1):
            if row.chrom != c:
                continue
            hx_span |= paint(nb, np.array([row.start10]), np.array([row.end10])).astype(np.uint8) * k
            hg = hox[hox.cluster == cl]
            hx_gene |= paint(nb, (hg.start - 10000).values, (hg.end + 10000).values).astype(np.uint8) * k
        hx_span[~readable] = 0
        hx_gene[~readable] = 0

        out[f"cls_{c}"] = cls
        out[f"hoxspan_{c}"] = hx_span
        out[f"hoxgene_{c}"] = hx_gene
        out[f"nonN_{c}"] = nonN.astype(np.uint8)
        counts = np.bincount(cls, minlength=8)
        terr.append([c, L, nb, int(readable.sum()), int(nonN.sum())] + counts.tolist()
                    + [int((hx_span > 0).sum()), int((hx_gene > 0).sum())])
        log(f"{c}: L={L} bins={nb} readable={readable.sum()} classes={counts.tolist()} hox={int((hx_span>0).sum())}")

    np.savez_compressed(a.out, **out)
    cols = ["chrom", "length", "bins", "readable_bins", "nonN_bp", "unreadable", "me3_only", "bivalent",
            "active", "ub_other", "flank", "quiet_genic", "quiet_inter", "hox_span_bins", "hox_gene_bins"]
    t = pd.DataFrame(terr, columns=cols)
    tot = t.drop(columns="chrom").sum()
    tot["chrom"] = "autosomes"
    t = pd.concat([t, tot.to_frame().T], ignore_index=True)
    t.to_csv(a.territory, sep="\t", index=False)
    r = tot["readable_bins"]
    log("territory share of readable bins: " + json.dumps(
        {k: round(float(tot[k]) / float(r), 5) for k in cols[6:15]}))
    hox_span.to_csv(a.territory.replace(".tsv", "_hox_clusters.tsv"), sep="\t")
    log("done")


if __name__ == "__main__":
    sys.exit(main())
