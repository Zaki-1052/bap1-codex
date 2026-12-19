# research/reviews/opus_audit/rederive_me3_compartment/build_labels.py
"""Blind rebuild of the 50 bp class labels from primary inputs (no Opus code consulted).

Outputs one npz with, per autosome:
  rf_<chr>    float32 readable fraction (non-N bases in the lab hard-masked mm10 / bin length)
  cls_<chr>   uint8 class code, separately for the two candidate control H2AK119ub peak sets
              (suffix _std for K119ub_ctrl.bed, _v3 for K119ub_ctrl_v3.bed)
  ovl_<chr>   uint8 DiffBind overlay 0 none, 1 up, 2 down, 3 invariant (priority up>down>inv)
  acd_<chr>   uint32 distance (bp) from bin midpoint to nearest K27ac_ctrl peak (0 inside)
  ac_<chr>    uint8 1 if bin overlaps a K27ac_ctrl peak
  acpk_<chr>  uint8 whole-peak label for K27ac_ctrl peaks: 0 not in a peak, 1 peak overlaps an
              up interval, 2 peak overlaps no DiffBind interval, 3 peak overlaps only down/invariant
  pc1i_<chr>  int32 index into pc1_values (25 kb bin), -1 if not in the PC1 table
and arrays pc1_values (adult_ctrl), pc1_chrom, pc1_start.
Class codes: 0 unreadable, 1 me3_only, 2 bivalent, 3 active, 4 ub_other, 5 flank,
6 quiet_genic, 7 quiet_inter. Readable = rf >= 0.5 (rf stored for the > 0.5 sensitivity).
"""
import gzip, sys, time
import numpy as np, pandas as pd, pysam

FA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
DB = "/data2/codex/repos/early-modality/data/PI/adult/"
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
OUT = sys.argv[1]
B = 50
FLANK = 5000
CHROMS = [f"chr{i}" for i in range(1, 20)]


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def read_bed(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    if (d.e <= d.s).any():
        raise ValueError(f"non-positive interval in {path}")
    return {c: g[["s", "e"]].to_numpy(np.int64) for c, g in d.groupby("c")}


def paint(iv, nb):
    """bool mask of bins overlapping any interval [s, e) by >= 1 bp."""
    m = np.zeros(nb + 1, np.int32)
    if iv is None or len(iv) == 0:
        return np.zeros(nb, bool)
    s = np.clip(iv[:, 0] // B, 0, nb)
    e = np.clip((iv[:, 1] - 1) // B + 1, 0, nb)
    np.add.at(m, s, 1)
    np.add.at(m, e, -1)
    return np.cumsum(m[:nb]) > 0


def merge(iv):
    iv = iv[np.argsort(iv[:, 0])]
    out = []
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce:
            ce = max(ce, e)
        else:
            out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce))
    return np.array(out, np.int64)


def nearest_dist(iv, pos):
    m = merge(iv)
    S, E = m[:, 0], m[:, 1]
    i = np.searchsorted(S, pos, side="right") - 1
    d = np.full(pos.shape, np.iinfo(np.int64).max, np.int64)
    ok = i >= 0
    inside = ok & (pos < E[np.clip(i, 0, None)])
    left = np.where(ok, pos - (E[np.clip(i, 0, None)] - 1), np.iinfo(np.int64).max)
    j = i + 1
    right = np.where(j < len(S), S[np.clip(j, 0, len(S) - 1)] - pos, np.iinfo(np.int64).max)
    d = np.minimum(left, right)
    d[inside] = 0
    return d


GENES_BED = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"
GENE_SOURCE = sys.argv[2] if len(sys.argv) > 2 else "biomodal_bed"


def gene_spans():
    if GENE_SOURCE == "biomodal_bed":
        d = pd.read_csv(GENES_BED, sep="\t")
        d = pd.DataFrame({"c": "chr" + d.Chromosome.astype(str), "s": d.Start.astype(np.int64), "e": d.End.astype(np.int64)})
        return {c: g[["s", "e"]].to_numpy(np.int64) for c, g in d.groupby("c")}
    if GENE_SOURCE != "gtf_all":
        raise ValueError(GENE_SOURCE)
    rows = []
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 5)
            if p[2] == "gene":
                rows.append((p[0], int(p[3]) - 1, int(p[4])))
    d = pd.DataFrame(rows, columns=["c", "s", "e"])
    return {c: g[["s", "e"]].to_numpy(np.int64) for c, g in d.groupby("c")}


def main():
    log(f"start gene source {GENE_SOURCE}")
    me3 = read_bed(EPI + "K27me3_ctrl.bed")
    ac = read_bed(EPI + "K27ac_ctrl.bed")
    k4 = read_bed(EPI + "K4me3_ctrl.bed")
    atac = read_bed(EPI + "ATAC_ctrl.bed")
    ubs = {"std": read_bed(EPI + "K119ub_ctrl.bed"), "v3": read_bed(EPI + "K119ub_ctrl_v3.bed")}
    up, down, inv = (read_bed(DB + f"K119ub_fullpeak_{x}.bed") for x in ("up", "down", "invariant"))
    genes = gene_spans()
    pc1 = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
    if not ((pc1.end - pc1.start) == 25000).all() or (pc1.start % 25000 != 0).any():
        raise ValueError("PC1 bins are not aligned 25 kb bins")
    out = {"pc1_values": pc1.adult_ctrl.to_numpy(np.float64),
           "pc1_chrom": pc1.chrom.to_numpy().astype("U5"),
           "pc1_start": pc1.start.to_numpy(np.int64)}
    fa = pysam.FastaFile(FA)
    multi_ovl = 0
    for c in CHROMS:
        L = fa.get_reference_length(c)
        nb = -(-L // B)
        seq = np.frombuffer(fa.fetch(c).encode("ascii"), np.uint8)
        if len(seq) != L:
            raise ValueError(c)
        nonN = (seq != ord("N")) & (seq != ord("n"))
        pad = np.zeros(nb * B, bool); pad[:L] = nonN
        lens = np.full(nb, B, np.float32); lens[-1] = L - (nb - 1) * B
        rf = pad.reshape(nb, B).sum(1).astype(np.float32) / lens
        readable = rf >= 0.5
        m_me3 = paint(me3.get(c), nb)
        m_act = paint(ac.get(c), nb) | paint(k4.get(c), nb) | paint(atac.get(c), nb)
        m_gene = paint(genes.get(c), nb)
        for tag, ub in ubs.items():
            m_ub = paint(ub.get(c), nb)
            allpk = [x for x in (me3.get(c), ac.get(c), k4.get(c), atac.get(c), ub.get(c)) if x is not None]
            allpk = np.vstack(allpk)
            dil = np.column_stack([np.maximum(allpk[:, 0] - FLANK, 0), allpk[:, 1] + FLANK])
            m_fl = paint(dil, nb)
            cls = np.full(nb, 7, np.uint8)
            cls[m_gene] = 6
            cls[m_fl] = 5
            cls[m_ub] = 4
            cls[m_act] = 3
            cls[m_me3] = 1
            cls[m_me3 & m_act] = 2
            cls[~readable] = 0
            out[f"cls_{tag}_{c}"] = cls
        mu, md, mi = paint(up.get(c), nb), paint(down.get(c), nb), paint(inv.get(c), nb)
        multi_ovl += int(((mu.astype(int) + md + mi) > 1).sum())
        ovl = np.zeros(nb, np.uint8)
        ovl[mi] = 3; ovl[md] = 2; ovl[mu] = 1
        out[f"ovl_{c}"] = ovl
        mid = np.arange(nb, dtype=np.int64) * B + B // 2
        out[f"acd_{c}"] = np.minimum(nearest_dist(ac[c], mid), 2**31).astype(np.uint32)
        out[f"ac_{c}"] = paint(ac[c], nb).astype(np.uint8)
        # whole-peak K27ac labels
        pk = ac[c]
        allcall = [x for x in (up.get(c), down.get(c), inv.get(c)) if x is not None]
        def ovl_any(peaks, ivs):
            if ivs is None or len(ivs) == 0:
                return np.zeros(len(peaks), bool)
            mm = merge(ivs)
            i = np.searchsorted(mm[:, 0], peaks[:, 1], side="left") - 1  # last call starting before peak end
            ok = i >= 0
            return ok & (mm[np.clip(i, 0, None), 1] > peaks[:, 0])
        pk_up = ovl_any(pk, up.get(c))
        pk_any = ovl_any(pk, np.vstack(allcall) if allcall else None)
        lab = np.where(pk_up, 1, np.where(~pk_any, 2, 3)).astype(np.uint8)
        acpk = np.zeros(nb, np.uint8)
        for v in (3, 2, 1):  # higher priority painted last
            acpk[paint(pk[lab == v], nb)] = v
        out[f"acpk_{c}"] = acpk
        sub = pc1[pc1.chrom == c]
        idx25 = np.full(nb * B // 25000 + 2, -1, np.int32)
        idx25[(sub.start.to_numpy() // 25000)] = sub.index.to_numpy(np.int32)
        out[f"pc1i_{c}"] = idx25[(np.arange(nb, dtype=np.int64) * B) // 25000]
        out[f"rf_{c}"] = rf
        log(f"{c} bins {nb} readable {readable.mean():.4f}")
    log(f"bins touching >1 DiffBind set: {multi_ovl}")
    np.savez_compressed(OUT, **out)
    log("done")


if __name__ == "__main__":
    main()
