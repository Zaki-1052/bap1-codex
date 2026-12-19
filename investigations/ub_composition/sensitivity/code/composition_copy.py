# research/investigations/ub_composition/sensitivity/code/composition_copy.py
# Copy of ../../code/composition.py (sha256 3b141e83...ade9 at copy time, 2026-12-19 10:15 UTC).
# Changes for the sensitivity study (label building only; class rules unchanged):
#   * --flank sets the flank radius (original constant 5000 bp).
#   * --fasta selects the reference used for the readable fraction (original: lab hard-masked mm10).
#     Chromosome lengths still come from the lab FASTA index and must agree with the chosen FASTA.
#   * --labels is required with --build, so the primary's labels_50bp.npz cannot be overwritten.
"""Whole-library composition of CUT&RUN fragments across control-defined chromatin classes.

Question (Opus O1): after Bap1 loss, does H2AK119ub leave Polycomb domains specifically,
or is the apparent loss indistinguishable from dilution by gains elsewhere (or a pervasive,
ESC-like rise in quiet chromatin)?

Every genomic 50 bp bin receives one class from control-only peak sets (priority rules below).
Each library's unique, MAPQ>=30 autosomal fragments are assigned by midpoint. The output is
the share of each library's fragments in each class. Shares are normalization-free within a
library. They cannot establish an absolute (per-nucleus) scale.

Classes (control adult consensus peaks from the lab's Func_annotation_v2 'Epi' folder):
  me3_only      control H3K27me3 peak, no control H3K27ac/H3K4me3/ATAC peak
  bivalent      control H3K27me3 peak overlapping an active control peak
  active        control H3K27ac, H3K4me3 or ATAC peak, no H3K27me3
  ub_other      control H2AK119ub peak outside the classes above
  flank         within FLANK bp of any class above
  quiet_genic   inside a GENCODE vM25 gene span, outside all of the above
  quiet_inter   everything else that is readable
  unreadable    <50% non-N bases in the laboratory (hard-masked) mm10 reference, or an assembly gap
Overlays (not part of the partition): adult DiffBind H2AK119ub full peaks up / down / invariant.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
FLANK = 5000
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
CODE = {c: i for i, c in enumerate(CLASSES)}

EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
PEAKS = {
    "me3": EPI / "K27me3_ctrl.bed",
    "ac": EPI / "K27ac_ctrl.bed",
    "k4": EPI / "K4me3_ctrl.bed",
    "atac": EPI / "ATAC_ctrl.bed",
    "ub": EPI / "K119ub_ctrl.bed",
}
OVERLAYS = {
    "ub_up": Path("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed"),
    "ub_down": Path("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_down.bed"),
    "ub_invariant": Path("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_invariant.bed"),
}
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
GAPS = Path("/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed")
LAB_FASTA = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
FRAG_DIR = Path("/data2/codex/work/retained/fragments")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")


def read_bed(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#",
                     names=["chrom", "start", "end"], dtype={0: str})
    df = df[df.chrom.isin(CHROMS)].copy()
    if len(df) == 0:
        raise ValueError(f"no autosomal intervals in {path}")
    return df


def paint(mask, starts, ends):
    """Set bins overlapped by [start, end) to True, using bin indices."""
    b0 = starts // BIN
    b1 = (ends - 1) // BIN + 1
    diff = np.zeros(mask.size + 1, dtype=np.int32)
    np.add.at(diff, b0, 1)
    np.add.at(diff, np.minimum(b1, mask.size), -1)
    mask |= np.cumsum(diff[:-1]) > 0


def readable_fraction(chrom, fai, fasta=LAB_FASTA):
    """Fraction of non-N bases per 50 bp bin in the chosen reference (default: laboratory reference)."""
    row = fai.loc[chrom]
    length, offset, linebases, linewidth = int(row[1]), int(row[2]), int(row[3]), int(row[4])
    nlines = (length + linebases - 1) // linebases
    with open(fasta, "rb") as fh:
        fh.seek(offset)
        raw = fh.read(nlines * linewidth)
    seq = np.frombuffer(raw, dtype=np.uint8)
    seq = seq[(seq != 10) & (seq != 13)][:length]
    if seq.size != length:
        raise RuntimeError(f"{chrom}: read {seq.size} bases, expected {length}")
    is_n = (seq == ord("N")) | (seq == ord("n"))
    nb = (length + BIN - 1) // BIN
    pad = np.zeros(nb * BIN, dtype=bool)
    pad[:length] = ~is_n
    return pad.reshape(nb, BIN).mean(axis=1)


def build_labels(sizes, out_npz, flank=FLANK, fasta=LAB_FASTA):
    fai = pd.read_csv(str(fasta) + ".fai", sep="\t", header=None, index_col=0)
    for chrom in CHROMS:
        if int(fai.loc[chrom][1]) != int(sizes[chrom]):
            raise RuntimeError(f"{chrom}: length {fai.loc[chrom][1]} in {fasta} differs from lab {sizes[chrom]}")
    beds = {k: read_bed(v) for k, v in PEAKS.items()}
    genes = pd.read_csv(GENES, sep="\t")
    genes = genes.rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"})
    genes["chrom"] = "chr" + genes["chrom"].astype(str)
    gaps = read_bed(GAPS)
    overlays = {k: read_bed(v) for k, v in OVERLAYS.items()}
    labels, ovl, readable = {}, {}, {}
    for chrom in CHROMS:
        nb = (sizes[chrom] + BIN - 1) // BIN
        m = {}
        for k, df in beds.items():
            m[k] = np.zeros(nb, dtype=bool)
            d = df[df.chrom == chrom]
            paint(m[k], d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        active = m["ac"] | m["k4"] | m["atac"]
        lab = np.full(nb, CODE["quiet_inter"], dtype=np.uint8)
        g = np.zeros(nb, dtype=bool)
        d = genes[genes.chrom == chrom]
        paint(g, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab[g] = CODE["quiet_genic"]
        core = m["me3"] | active | m["ub"]
        # dilate core by the flank radius using a running window sum
        w = flank // BIN
        cs = np.concatenate([[0], np.cumsum(core.astype(np.int32))])
        idx = np.arange(nb)
        lo = np.clip(idx - w, 0, nb)
        hi = np.clip(idx + w + 1, 0, nb)
        near = (cs[hi] - cs[lo]) > 0
        lab[near] = CODE["flank"]
        lab[m["ub"]] = CODE["ub_other"]
        lab[active & ~m["me3"]] = CODE["active"]
        lab[active & m["me3"]] = CODE["bivalent"]
        lab[m["me3"] & ~active] = CODE["me3_only"]
        rf = readable_fraction(chrom, fai, fasta)
        gp = np.zeros(nb, dtype=bool)
        d = gaps[gaps.chrom == chrom]
        paint(gp, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab[(rf < 0.5) | gp] = CODE["unreadable"]
        labels[chrom] = lab
        readable[chrom] = rf.astype(np.float32)
        o = np.zeros(nb, dtype=np.uint8)  # 0 none, 1 up, 2 down, 3 invariant
        for code, k in [(3, "ub_invariant"), (2, "ub_down"), (1, "ub_up")]:
            mm = np.zeros(nb, dtype=bool)
            dd = overlays[k][overlays[k].chrom == chrom]
            paint(mm, dd.start.to_numpy(np.int64), dd.end.to_numpy(np.int64))
            o[mm] = code
        ovl[chrom] = o
        print(chrom, {c: int((lab == i).sum()) for c, i in CODE.items()}, file=sys.stderr, flush=True)
    np.savez_compressed(out_npz, **{f"lab_{c}": labels[c] for c in CHROMS},
                        **{f"ovl_{c}": ovl[c] for c in CHROMS},
                        **{f"rf_{c}": readable[c] for c in CHROMS})


def library_counts(srr, labels, ovl):
    t = pq.read_table(FRAG_DIR / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_all = len(t)
    t = t[t.mapq >= 30]
    n_q30 = len(t)
    t = t.drop_duplicates(["ch", "left", "span"])
    n_unique = len(t)
    cls = np.zeros(len(CLASSES), dtype=np.int64)
    ov = np.zeros(4, dtype=np.int64)
    for ch, sub in t.groupby("ch"):
        chrom = f"chr{int(ch)}"
        mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        lab = labels[chrom]
        mid = np.minimum(mid, lab.size - 1)
        cls += np.bincount(lab[mid], minlength=len(CLASSES))
        ov += np.bincount(ovl[chrom][mid], minlength=4)
    rec = {"srr": srr, "n_all": n_all, "n_q30": n_q30, "n_unique": n_unique}
    rec.update({f"n_{c}": int(cls[i]) for i, c in enumerate(CLASSES)})
    rec.update({"n_ov_up": int(ov[1]), "n_ov_down": int(ov[2]), "n_ov_invariant": int(ov[3])})
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--flank", type=int, default=FLANK)
    ap.add_argument("--fasta", default=str(LAB_FASTA))
    ap.add_argument("--pattern", required=False, help="regex on public_name, e.g. '^H2AK119ubLate'")
    ap.add_argument("--out", required=False)
    a = ap.parse_args()
    sizes = pd.read_csv(str(LAB_FASTA) + ".fai", sep="\t", header=None, index_col=0)[1].to_dict()
    if a.build:
        if Path(a.labels).resolve() == Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"):
            raise SystemExit("refusing to overwrite the primary labels_50bp.npz")
        if a.flank % BIN:
            raise SystemExit("flank must be a multiple of the bin size")
        Path(a.labels).parent.mkdir(parents=True, exist_ok=True)
        build_labels(sizes, a.labels, a.flank, Path(a.fasta))
        return
    z = np.load(a.labels)
    labels = {c: z[f"lab_{c}"] for c in CHROMS}
    ovl = {c: z[f"ovl_{c}"] for c in CHROMS}
    terr = {cl: sum(int((labels[c] == i).sum()) for c in CHROMS) * BIN for cl, i in CODE.items()}
    terr_ov = {k: sum(int((ovl[c] == i).sum()) for c in CHROMS) * BIN for k, i in [("up", 1), ("down", 2), ("invariant", 3)]}
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.contains(a.pattern, regex=True)]
    meta = meta[meta.run_accession.map(lambda s: (FRAG_DIR / f"{s}.parquet").exists())]
    if meta.empty:
        raise SystemExit("no matching fragment files")
    recs = []
    for _, r in meta.iterrows():
        rec = library_counts(r.run_accession, labels, ovl)
        rec.update({"public_name": r.public_name, "date": r.collection_date, "age": r.age, "sex": r.sex,
                    "genotype": "mut" if "Mut" in r.public_name else "ctrl"})
        recs.append(rec)
        print(json.dumps(rec), file=sys.stderr, flush=True)
    df = pd.DataFrame(recs)
    df.to_csv(a.out, sep="\t", index=False)
    pd.Series({**{f"bp_{k}": v for k, v in terr.items()}, **{f"bp_ov_{k}": v for k, v in terr_ov.items()}}).to_csv(
        a.out.replace(".tsv", "_territory.tsv"), sep="\t", header=False)


if __name__ == "__main__":
    main()
