# research/reviews/opus_audit/snp_blocks/verify/code/build_sites_v.py
"""Verifier site table (independent of the auditor's build_sites.py / sites.npz).

Input: per-strain hom-ALT PASS SNP lists from extract_vcf.sh. Union with a strain bitmask; sites whose ALT
differs between strains are dropped. REF checked against the full UCSC mm10 FASTA; lab hard-masked FASTA
base recorded. Writes:
  sites_v.parquet            all union sites (chrom, pos1, ref, alt, mask, n_classical, labN)
  shared11.bed               sites ALT in all 11 classical strains, REF in B6NJ and B10J, not N in lab ref
  ref129_chr14.bed           chr14:30-32 Mb sites ALT in >=1 of the three 129 strains, not N in lab ref
  b6nj_private.bed           sites ALT only in C57BL/6NJ, not N in lab ref
  gap_counts.tsv             union / shared sites per Mb in chr8:40-52 before and after the lab-N filter
Usage: python build_sites_v.py <vcfsites_dir> <out_dir>
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

CLASSICAL = ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd", "FVB_NJ", "BALB_cJ", "DBA_2J", "CBA_J", "C3H_HeJ", "A_J", "AKR_J", "NOD_ShiLtJ"]
B6SUB = ["C57BL_6NJ", "C57BL_10J"]
STR = CLASSICAL + B6SUB
FULL = "/data2/codex/work/reference_data/mm10_full/mm10.fa"
LAB = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
CHR = [str(i) for i in range(1, 20)] + ["X"]

def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)

def main(vdir, odir):
    vdir, odir = Path(vdir), Path(odir)
    parts = []
    for k, s in enumerate(STR):
        d = pd.read_csv(vdir / f"{s}.tsv.gz", sep="\t", header=None, names=["chrom", "pos1", "ref", "alt"], dtype={"chrom": str})
        d = d[d.chrom.isin(CHR)]
        d["bit"] = 1 << k
        log(s, len(d))
        parts.append(d)
    A = pd.concat(parts)
    g = A.groupby(["chrom", "pos1"])
    U = g.agg(ref=("ref", "first"), nalt=("alt", "nunique"), alt=("alt", "first"), mask=("bit", "sum")).reset_index()
    log("union", len(U), "inconsistent alt dropped", int((U.nalt > 1).sum()))
    U = U[U.nalt == 1].drop(columns="nalt")
    U["chrom"] = "chr" + U.chrom
    full, lab = pysam.FastaFile(FULL), pysam.FastaFile(LAB)
    fb, lb = [], []
    U = U.sort_values(["chrom", "pos1"]).reset_index(drop=True)
    fr = np.empty(len(U), "U1"); lr = np.empty(len(U), "U1")
    for c, idx in U.groupby("chrom").indices.items():
        sf = np.frombuffer(full.fetch(c).upper().encode(), "S1")
        sl = np.frombuffer(lab.fetch(c).upper().encode(), "S1")
        p = U.pos1.to_numpy()[idx] - 1
        fr[idx] = sf[p].astype("U1"); lr[idx] = sl[p].astype("U1")
    bad = fr != U.ref.to_numpy()
    log("REF mismatches vs full mm10", int(bad.sum()))
    U["labN"] = lr == "N"
    m = U["mask"].to_numpy()
    cl = sum(1 << STR.index(s) for s in CLASSICAL)
    U["n_classical"] = sum(((m >> STR.index(s)) & 1) for s in CLASSICAL)
    b6s = sum(1 << STR.index(s) for s in B6SUB)
    U["b6sub_alt"] = (m & b6s) > 0
    U = U[~bad]
    U.to_parquet(odir / "sites_v.parquet", index=False)
    def bed(df, f):
        df.assign(s=df.pos1 - 1)[["chrom", "s", "pos1"]].to_csv(odir / f, sep="\t", header=False, index=False)
        log(f, len(df))
    sh = U[(U.n_classical == 11) & ~U.b6sub_alt & ~U.labN]
    bed(sh, "shared11.bed")
    b129 = sum(1 << STR.index(s) for s in ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd"])
    r129 = U[(U.chrom == "chr14") & (U.pos1 > 30_000_000) & (U.pos1 <= 32_000_000) & ((U["mask"] & b129) > 0) & ~U.labN & ~U.b6sub_alt]
    bed(r129, "ref129_chr14.bed")
    nj = U[(U["mask"] == (1 << STR.index("C57BL_6NJ"))) & ~U.labN]
    bed(nj, "b6nj_private.bed")
    x = U[(U.chrom == "chr8") & (U.pos1 > 40e6) & (U.pos1 <= 52e6)].copy()
    x["mb"] = (x.pos1 - 1) // 1_000_000
    gc = x.groupby("mb").agg(union=("pos1", "size"), union_notlabN=("labN", lambda v: int((~v).sum())),
                             n_classical_ge6=("n_classical", lambda v: int((v >= 6).sum())),
                             shared11=("n_classical", lambda v: int((v == 11).sum())))
    gc["shared11_notlabN"] = x[(x.n_classical == 11) & ~x.labN].groupby("mb").size().reindex(gc.index, fill_value=0)
    gc["ge6_notlabN"] = x[(x.n_classical >= 6) & ~x.labN].groupby("mb").size().reindex(gc.index, fill_value=0)
    gc.to_csv(odir / "gap_counts.tsv", sep="\t")
    log("chr8 40-52 Mb site counts\n" + gc.to_string())

if __name__ == "__main__":
    main(*sys.argv[1:])
