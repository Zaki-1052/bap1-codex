# research/investigations/ub_composition/esc_control/code/esc_composition.py
"""Positive control for the cerebellar H2AK119ub composition test in Bap1-KO mouse ESCs.

Data: Conway et al. 2021 (Mol Cell, GSE162739) E14 WT+empty-vector and Bap1-KO+empty-vector
ChIP-Rx libraries, as sampled and aligned by Astra (16 blocks x 125,000 pairs per run,
unmasked mm10 + dm6, species-exclusive unique pairs; see
research/investigations/polycomb/conway_record.md). This script does not realign anything.

Stage `labels` paints every autosomal 50 bp bin with one class, using WT-only data that are
independent of the compared EV libraries (the non-vector WT H3K27me3, H3K27ac and H2AK119ub1
peak files GSM4958808, GSM4958814, GSM4958805). The priority rules mirror the cerebellar
classes in ../../code/composition.py, except that 'active' uses H3K27ac only (no H3K4me3 or
ATAC exist for these ESCs):

  me3_only    WT H3K27me3 peak, no WT H3K27ac peak          (Polycomb domains)
  bivalent    WT H3K27me3 peak overlapping a WT H3K27ac peak
  active      WT H3K27ac peak, no WT H3K27me3 peak
  ub_other    WT H2AK119ub1 peak outside the classes above
  flank       within 5 kb of any class above
  quiet_genic inside a GENCODE vM25 gene span, outside all of the above
  quiet_inter everything else

Three alternative 'unreadable' masks are stored as bits and applied at count time:
  esc   (bit 0) bin <50% non-N in the full mm10 FASTA, or touching an mm10 gap, or touching the
                ENCODE mm10 blacklist v2 (primary for these ChIP data)
  lab   (bit 1) bin <50% non-N in the laboratory hard-masked mm10 or touching a gap; this is the
                exact readable territory of the cerebellar analysis
  gaps  (bit 2) bin <50% non-N in the full mm10 or touching a gap (no blacklist)
Two overlay bits split classes without changing the partition:
  bit 0 near_pc: within 5 kb of a WT H3K27me3 or WT H2AK119ub1 peak (splits 'flank')
  bit 1 deep:    no peak of any WT class within 25 kb (identifies 'deep quiet' bins)

Stage `counts` assigns each retained autosomal mouse fragment by midpoint (left + (span-1)//2,
Astra's convention) and tallies library x fragment mode (all / unique endpoints) x mask x
chromosome x sampling stratum x (class*4 + overlay).
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
FLANK = 5000
DEEP = 25000
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
CODE = {c: i for i, c in enumerate(CLASSES)}
UNREAD = 7
NCOMP = 32          # (7 classes + unreadable) x 4 overlay states
MASKS = ["esc", "lab", "gaps"]
MODES = ["all", "unique"]
STRATA = 16

CONWAY = Path("/data2/codex/work/retained/polycomb/conway")
PC_RES = Path("/data2/codex/research/investigations/polycomb/results")
# Peak sets. 'nonvector' (primary) uses WT libraries that are not among the compared EV profiles.
# 'ev1'/'ev2' take H3K27me3 and H2AK119ub1 peaks from the WT-EV rep1/rep2 libraries themselves, to measure
# how much defining classes from the compared control libraries biases the genotype effects (no EV H3K27ac exists).
PEAK_SETS = {"nonvector": {"me3": "GSM4958808", "ac": "GSM4958814", "ub": "GSM4958805"},
             "ev1": {"me3": "GSM4958831", "ac": "GSM4958814", "ub": "GSM4958827"},
             "ev2": {"me3": "GSM5315895", "ac": "GSM4958814", "ub": "GSM5315894"}}
PEAK_GSM = PEAK_SETS["nonvector"]
PEAK_TABLE = PC_RES / "conway_peak_sources.tsv"
SCALES = PC_RES / "conway_ev_scales.tsv"
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
GAPS = Path("/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed")
BLACKLIST = Path("/data2/rs_256/workdir/milo/joint_state/h2az-joint-states-pipeline/resources/mm10-blacklist.v2.bed.gz")
FULL_FA = Path("/data2/codex/work/reference_data/mm10_full/mm10.fa")
CEREB_LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")  # holds lab-reference rf_*
ALIGNED = CONWAY / "full" / "aligned"
READ_META = CONWAY / "full" / "read_meta"
SCRATCH = Path("/data2/codex/work/scratch/opus/esc_control")
LABELS = SCRATCH / "esc_labels_50bp.npz"
COUNTS = SCRATCH / "esc_counts.npz"


def use_peakset(name):
    """Point labels, counts and peak files at one peak set ('nonvector' keeps the original names)."""
    global PEAK_GSM, LABELS, COUNTS
    PEAK_GSM = PEAK_SETS[name]
    suffix = "" if name == "nonvector" else f"_{name}"
    LABELS = SCRATCH / f"esc_labels_50bp{suffix}.npz"
    COUNTS = SCRATCH / f"esc_counts{suffix}.npz"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def read_bed(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#",
                     names=["chrom", "start", "end"], dtype={0: str})
    df = df[df.chrom.isin(CHROMS)].copy()
    if df.empty:
        raise ValueError(f"no autosomal intervals in {path}")
    if not (df.start < df.end).all():
        raise ValueError(f"empty or inverted interval in {path}")
    return df


def paint(mask, starts, ends):
    """Set bins overlapped by any [start, end) to True."""
    b0 = starts // BIN
    b1 = np.minimum((ends - 1) // BIN + 1, mask.size)
    diff = np.zeros(mask.size + 1, dtype=np.int32)
    np.add.at(diff, b0, 1)
    np.add.at(diff, b1, -1)
    mask |= np.cumsum(diff[:-1]) > 0


def dilate(core, radius):
    """True for bins with a core bin within `radius` bp (bin-resolution)."""
    w = radius // BIN
    nb = core.size
    cs = np.concatenate([[0], np.cumsum(core.astype(np.int64))])
    idx = np.arange(nb)
    return (cs[np.clip(idx + w + 1, 0, nb)] - cs[np.clip(idx - w, 0, nb)]) > 0


def readable_fraction(fasta, fai, chrom):
    """Fraction of non-N bases per 50 bp bin."""
    length, offset, linebases, linewidth = (int(fai.loc[chrom, k]) for k in [1, 2, 3, 4])
    nlines = (length + linebases - 1) // linebases
    with open(fasta, "rb") as fh:
        fh.seek(offset)
        raw = fh.read(nlines * linewidth)
    seq = np.frombuffer(raw, dtype=np.uint8)
    seq = seq[(seq != 10) & (seq != 13)][:length]
    if seq.size != length:
        raise RuntimeError(f"{chrom}: read {seq.size} bases, expected {length}")
    ok = ~((seq == ord("N")) | (seq == ord("n")))
    nb = (length + BIN - 1) // BIN
    pad = np.zeros(nb * BIN, dtype=bool)
    pad[:length] = ok
    return pad.reshape(nb, BIN).mean(axis=1)


def build_labels():
    src = pd.read_csv(PEAK_TABLE, sep="\t").set_index("gsm")
    peaks = {}
    provenance = {}
    for key, gsm in PEAK_GSM.items():
        path = CONWAY / "peaks" / f"{gsm}.bed.gz"
        digest = sha256(path)
        if digest != src.loc[gsm, "sha256"]:
            raise RuntimeError(f"{path} sha256 {digest} differs from {PEAK_TABLE}")
        peaks[key] = read_bed(path)
        provenance[key] = dict(gsm=gsm, title=src.loc[gsm, "title"], path=str(path), sha256=digest,
                               autosomal_intervals=len(peaks[key]))
    genes = pd.read_csv(GENES, sep="\t").rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"})
    genes["chrom"] = "chr" + genes["chrom"].astype(str)
    genes = genes[genes.chrom.isin(CHROMS)]
    gaps = read_bed(GAPS)
    black = read_bed(BLACKLIST)
    fai = pd.read_csv(str(FULL_FA) + ".fai", sep="\t", header=None, index_col=0)
    cereb = np.load(CEREB_LABELS)
    out = {}
    summary = []
    for chrom in CHROMS:
        length = int(fai.loc[chrom, 1])
        nb = (length + BIN - 1) // BIN
        m = {}
        for key, df in peaks.items():
            m[key] = np.zeros(nb, dtype=bool)
            d = df[df.chrom == chrom]
            paint(m[key], d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab = np.full(nb, CODE["quiet_inter"], dtype=np.uint8)
        g = np.zeros(nb, dtype=bool)
        d = genes[genes.chrom == chrom]
        paint(g, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab[g] = CODE["quiet_genic"]
        core = m["me3"] | m["ac"] | m["ub"]
        lab[dilate(core, FLANK)] = CODE["flank"]
        lab[m["ub"]] = CODE["ub_other"]
        lab[m["ac"] & ~m["me3"]] = CODE["active"]
        lab[m["ac"] & m["me3"]] = CODE["bivalent"]
        lab[m["me3"] & ~m["ac"]] = CODE["me3_only"]
        ovl = (dilate(m["me3"] | m["ub"], FLANK).astype(np.uint8)
               | (~dilate(core, DEEP)).astype(np.uint8) << 1)
        rf_full = readable_fraction(FULL_FA, fai, chrom)
        rf_lab = cereb[f"rf_{chrom}"]
        if rf_lab.size != nb:
            raise RuntimeError(f"{chrom}: lab readable array {rf_lab.size} bins, expected {nb}")
        gp = np.zeros(nb, dtype=bool)
        d = gaps[gaps.chrom == chrom]
        paint(gp, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        bl = np.zeros(nb, dtype=bool)
        d = black[black.chrom == chrom]
        paint(bl, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        mask_esc = (rf_full < 0.5) | gp | bl
        mask_lab = (rf_lab < 0.5) | gp
        mask_gaps = (rf_full < 0.5) | gp
        bits = (mask_esc.astype(np.uint8) | mask_lab.astype(np.uint8) << 1 | mask_gaps.astype(np.uint8) << 2)
        out[f"lab_{chrom}"] = lab
        out[f"ovl_{chrom}"] = ovl
        out[f"mask_{chrom}"] = bits
        summary.append(dict(chrom=chrom, bins=nb, **{c: int((lab == i).sum()) for c, i in CODE.items()},
                            mask_esc=int(mask_esc.sum()), mask_lab=int(mask_lab.sum()), mask_gaps=int(mask_gaps.sum()),
                            blacklist=int(bl.sum()), near_pc=int((ovl & 1).sum()), deep=int((ovl >> 1 & 1).sum())))
        print(json.dumps(summary[-1]), file=sys.stderr, flush=True)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(LABELS, **out)
    meta = dict(peaks=provenance, genes=str(GENES), genes_sha256=sha256(GENES), gaps=str(GAPS), gaps_sha256=sha256(GAPS),
                blacklist=str(BLACKLIST), blacklist_sha256=sha256(BLACKLIST), full_fasta_fai=str(FULL_FA) + ".fai",
                lab_readable=str(CEREB_LABELS), labels=str(LABELS), labels_sha256=sha256(LABELS),
                bin=BIN, flank=FLANK, deep=DEEP)
    return pd.DataFrame(summary), meta


def load_labels():
    z = np.load(LABELS)
    return ({c: z[f"lab_{c}"] for c in CHROMS}, {c: z[f"ovl_{c}"] for c in CHROMS}, {c: z[f"mask_{c}"] for c in CHROMS})


def composite(lab, ovl, bits, m):
    """Class (or 7 if masked under mask m) * 4 + overlay."""
    cls = np.where((bits >> m) & 1, UNREAD, lab).astype(np.int64)
    return cls * 4 + ovl.astype(np.int64)


def territory(labels):
    """Base pairs per mask x chromosome x composite code (last partial bin counted at its true width)."""
    lab, ovl, bits = labels
    fai = pd.read_csv(str(FULL_FA) + ".fai", sep="\t", header=None, index_col=0)
    t = np.zeros((len(MASKS), len(CHROMS), NCOMP), dtype=np.int64)
    for k, chrom in enumerate(CHROMS):
        length = int(fai.loc[chrom, 1])
        w = np.full(lab[chrom].size, BIN, dtype=np.int64)
        w[-1] = length - (lab[chrom].size - 1) * BIN
        for m in range(len(MASKS)):
            t[m, k] = np.bincount(composite(lab[chrom], ovl[chrom], bits[chrom], m), weights=w, minlength=NCOMP)
    return t


def libraries():
    s = pd.read_csv(SCALES, sep="\t")
    if len(s) != 14 or set(s.cell) != {"vec_wt", "vec_ko"}:
        raise RuntimeError("expected the 14 E14 empty-vector profiles in conway_ev_scales.tsv")
    return s


def count_library(run, info, labels):
    lab, ovl, bits = labels
    path = ALIGNED / f"{run}.parquet"
    d = pq.read_table(path, columns=["ch", "left", "span", "stratum", "duplicate"]).to_pandas()
    if len(d) != info.autosomes or int((~d.duplicate).sum()) != info.unique_endpoints:
        raise RuntimeError(f"{run}: {len(d)} rows / {(~d.duplicate).sum()} unique differ from conway_ev_scales.tsv")
    blocks = json.loads((READ_META / f"{run}_blocks.json").read_text())["byblock"]
    if not np.array_equal(np.bincount(d.stratum, minlength=STRATA), blocks["auto"]):
        raise RuntimeError(f"{run}: stratum counts differ from read_meta blocks")
    arr = np.zeros((len(MODES), len(MASKS), len(CHROMS), STRATA, NCOMP), dtype=np.int64)
    for k, chrom in enumerate(CHROMS):
        sub = d[d.ch == k + 1]
        mid = sub.left.to_numpy(np.int64) + (sub.span.to_numpy(np.int64) - 1) // 2
        b = mid // BIN
        if b.size and b.max() >= lab[chrom].size:
            raise RuntimeError(f"{run} {chrom}: midpoint beyond chromosome")
        st = sub.stratum.to_numpy(np.int64)
        uniq = ~sub.duplicate.to_numpy()
        for m in range(len(MASKS)):
            comp = composite(lab[chrom][b], ovl[chrom][b], bits[chrom][b], m)
            key = st * NCOMP + comp
            for j, keep in enumerate([np.ones(b.size, dtype=bool), uniq]):
                arr[j, m, k] = np.bincount(key[keep], minlength=STRATA * NCOMP).reshape(STRATA, NCOMP)
    if arr[0, 0].sum() != info.autosomes or arr[1, 0].sum() != info.unique_endpoints:
        raise RuntimeError(f"{run}: tallies do not sum to fragment totals")
    return arr


def direct_check(run):
    """Independent recount: fragments whose midpoint bin overlaps a WT H3K27me3 peak, by searchsorted
    on merged peak intervals widened to bin edges. Should equal me3_only + bivalent before masking."""
    me3 = read_bed(CONWAY / "peaks" / f"{PEAK_GSM['me3']}.bed.gz")
    d = pq.read_table(ALIGNED / f"{run}.parquet", columns=["ch", "left", "span"]).to_pandas()
    total = 0
    for k, chrom in enumerate(CHROMS):
        p = me3[me3.chrom == chrom]
        # bin b is painted iff some peak has start < (b+1)*BIN and end > b*BIN
        lo = (p.start.to_numpy(np.int64) // BIN)
        hi = (p.end.to_numpy(np.int64) - 1) // BIN + 1
        order = np.argsort(lo)
        lo, hi = lo[order], hi[order]
        hi = np.maximum.accumulate(hi)
        sub = d[d.ch == k + 1]
        b = (sub.left.to_numpy(np.int64) + (sub.span.to_numpy(np.int64) - 1) // 2) // BIN
        j = np.searchsorted(lo, b, side="right") - 1
        inside = (j >= 0) & (b < hi[np.maximum(j, 0)])
        total += int(inside.sum())
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["labels", "counts"])
    ap.add_argument("--peaks", choices=list(PEAK_SETS), default="nonvector")
    ap.add_argument("--out", default=None, help="default results/ (nonvector) or results/peakset_<name>/")
    a = ap.parse_args()
    use_peakset(a.peaks)
    base = Path(__file__).resolve().parents[1] / "results"
    out = Path(a.out) if a.out else (base if a.peaks == "nonvector" else base / f"peakset_{a.peaks}")
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "labels":
        summary, meta = build_labels()
        summary.to_csv(out / "label_bins_by_chrom.tsv", sep="\t", index=False)
        (out / "label_provenance.json").write_text(json.dumps(meta, indent=1))
        return
    labels = load_labels()
    t = territory(labels)
    lib = libraries()
    arr = np.zeros((len(lib), len(MODES), len(MASKS), len(CHROMS), STRATA, NCOMP), dtype=np.int64)
    checks = []
    for i, r in enumerate(lib.itertuples(index=False)):
        arr[i] = count_library(r.run_accession, r, labels)
        # Independent check of the painting and midpoint assignment for the Polycomb-domain classes,
        # ignoring masks: interval search versus the label lookup.
        direct = direct_check(r.run_accession)
        lab, ovl, bits = labels
        d = pq.read_table(ALIGNED / f"{r.run_accession}.parquet", columns=["ch", "left", "span"]).to_pandas()
        via_labels = 0
        for k, chrom in enumerate(CHROMS):
            sub = d[d.ch == k + 1]
            b = (sub.left.to_numpy(np.int64) + (sub.span.to_numpy(np.int64) - 1) // 2) // BIN
            via_labels += int(np.isin(lab[chrom][b], [CODE["me3_only"], CODE["bivalent"]]).sum())
        checks.append(dict(gsm=r.gsm, run=r.run_accession, title=r.title, autosomes=r.autosomes,
                           unique=r.unique_endpoints, me3_painted_direct=direct, me3_painted_labels=via_labels,
                           agree=direct == via_labels))
        print(json.dumps(checks[-1]), file=sys.stderr, flush=True)
    np.savez_compressed(COUNTS, counts=arr, territory=t,
                        gsm=lib.gsm.to_numpy(str), run=lib.run_accession.to_numpy(str))
    pd.DataFrame(checks).to_csv(out / "count_checks.tsv", sep="\t", index=False)
    # Long, compact tables for the research record (summed over strata; strata kept in scratch npz).
    rows = []
    for i, r in enumerate(lib.itertuples(index=False)):
        for j, mode in enumerate(MODES):
            for m, mask in enumerate(MASKS):
                per = arr[i, j, m].sum(axis=1)  # chrom x comp
                for k, chrom in enumerate(CHROMS):
                    for c in np.flatnonzero(per[k]):
                        rows.append((r.gsm, mode, mask, chrom, c // 4, c % 4, int(per[k, c])))
    long = pd.DataFrame(rows, columns=["gsm", "mode", "mask", "chrom", "class_code", "overlay", "n"])
    long["class"] = long.class_code.map(dict(enumerate(CLASSES + ["unreadable"])))
    long.to_csv(out / "fragment_counts_by_chrom.tsv.gz", sep="\t", index=False)
    trows = []
    for m, mask in enumerate(MASKS):
        for k, chrom in enumerate(CHROMS):
            for c in np.flatnonzero(t[m, k]):
                trows.append((mask, chrom, c // 4, c % 4, int(t[m, k, c])))
    terr = pd.DataFrame(trows, columns=["mask", "chrom", "class_code", "overlay", "bp"])
    terr["class"] = terr.class_code.map(dict(enumerate(CLASSES + ["unreadable"])))
    terr.to_csv(out / "territory_by_chrom.tsv.gz", sep="\t", index=False)
    with open(out / "counts_provenance.json", "w") as fh:
        json.dump(dict(labels=str(LABELS), labels_sha256=sha256(LABELS), peaks=PEAK_GSM, scratch_counts=str(COUNTS),
                       aligned={r.run_accession: sha256(ALIGNED / f"{r.run_accession}.parquet") for r in lib.itertuples()}),
                  fh, indent=1)


if __name__ == "__main__":
    main()
