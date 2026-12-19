# research/reviews/opus_audit/snp_blocks/code/build_sites.py
"""Build the strain-informative SNP site table from Mouse Genomes Project REL-1505 strain-specific VCFs.

Keeps, per strain, biallelic SNPs on chr1-19 and chrX with FILTER=PASS, sample FI=1 and GT=1/1.
Union over strains with a per-site strain bitmask. Checks every REF against the full UCSC mm10 FASTA
(C57BL/6J, the reference the VCFs were called against); drops mismatches and loudly reports their count.
Flags sites whose base is N in the lab's hard-masked Bowtie 2 / STAR reference (lab BAMs cannot be
trusted there) and sites alt in both C57BL/6NJ and C57BL/10J (likely B6J reference errors; excluded
from block calling, kept as a diagnostic).

Usage: python build_sites.py <vcf_dir> <out.npz>
"""
import subprocess, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

STRAINS = ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd", "C57BL_6NJ", "C57BL_10J", "FVB_NJ", "BALB_cJ",
           "DBA_2J", "CBA_J", "C3H_HeJ", "A_J", "AKR_J", "NOD_ShiLtJ"]
CHROMS = [str(i) for i in range(1, 20)] + ["X"]
FULL = "/data2/codex/work/reference_data/mm10_full/mm10.fa"
LAB = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
AWK = r"""BEGIN{FS=OFS="\t"} !/^#/ && $7=="PASS" && length($4)==1 && length($5)==1 && $4~/^[ACGT]$/ && $5~/^[ACGT]$/ {
  n=split($10,a,":"); if (a[1]=="1/1" && a[n]=="1") print $1,$2,$4,$5 }"""


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def read_strain(vcf):
    p1 = subprocess.Popen(["zcat", str(vcf)], stdout=subprocess.PIPE)
    p2 = subprocess.Popen(["awk", AWK], stdin=p1.stdout, stdout=subprocess.PIPE)
    p1.stdout.close()
    d = pd.read_csv(p2.stdout, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"],
                    dtype={"chrom": str, "pos": np.int64, "ref": str, "alt": str})
    if p2.wait() != 0 or p1.wait() != 0:
        raise RuntimeError(f"decompression/filter failed for {vcf}")
    return d[d.chrom.isin(CHROMS)]


def main(vcf_dir, out):
    vcf_dir = Path(vcf_dir)
    parts = []
    for k, s in enumerate(STRAINS):
        f = vcf_dir / f"{s}.mgp.v5.snps.dbSNP142.vcf.gz"
        if not f.exists():
            raise FileNotFoundError(f)
        d = read_strain(f)
        d["bit"] = np.uint16(1 << k)
        log(s, "PASS hom-alt biallelic SNPs on 1-19,X:", len(d))
        parts.append(d)
    A = pd.concat(parts, ignore_index=True)
    g = A.groupby(["chrom", "pos"], sort=False)
    U = g.agg(ref=("ref", "first"), alt=("alt", "first"), nalt=("alt", "nunique"), nref=("ref", "nunique"),
              mask=("bit", "sum")).reset_index()
    bad = (U.nalt > 1) | (U.nref > 1)
    log("union sites", len(U), "multi-allelic across strains dropped", int(bad.sum()))
    U = U[~bad].copy()
    U["chrom"] = "chr" + U.chrom
    order = {c: i for i, c in enumerate(["chr" + c for c in CHROMS])}
    U["ci"] = U.chrom.map(order).astype(np.int8)
    U = U.sort_values(["ci", "pos"]).reset_index(drop=True)
    full = pysam.FastaFile(FULL)
    lab = pysam.FastaFile(LAB)
    fref = np.empty(len(U), dtype="S1")
    lref = np.empty(len(U), dtype="S1")
    for c, idx in U.groupby("chrom").indices.items():
        sf = full.fetch(c).upper().encode()
        sl = lab.fetch(c).upper().encode()
        if len(sf) != len(sl):
            raise RuntimeError(f"length mismatch {c} full {len(sf)} lab {len(sl)}")
        p = U.pos.to_numpy()[idx] - 1
        bf = np.frombuffer(sf, dtype="S1")
        bl = np.frombuffer(sl, dtype="S1")
        fref[idx] = bf[p]
        lref[idx] = bl[p]
    mism = fref != U.ref.to_numpy().astype("S1")
    log("REF disagreements with full mm10 FASTA:", int(mism.sum()), "of", len(U))
    if mism.mean() > 0.001:
        raise RuntimeError("REF disagreement rate above 0.1%: coordinate or naming problem")
    U = U[~mism].reset_index(drop=True)
    labN = (lref[~mism] == b"N")
    if "C57BL_6NJ" in STRAINS and "C57BL_10J" in STRAINS:
        b6nj = 1 << STRAINS.index("C57BL_6NJ")
        b10 = 1 << STRAINS.index("C57BL_10J")
        refsus = ((U["mask"].to_numpy() & b6nj) > 0) & ((U["mask"].to_numpy() & b10) > 0)
    else:  # test runs with a strain subset
        refsus = np.zeros(len(U), bool)
    log("lab-masked (N) sites", int(labN.sum()), "B6NJ&B10J-alt (reference-suspect) sites", int(refsus.sum()))
    np.savez_compressed(out, chrom=np.array(["chr" + c for c in CHROMS]), ci=U.ci.to_numpy(),
                        pos0=(U.pos.to_numpy() - 1).astype(np.int32),
                        ref=U.ref.to_numpy().astype("S1").view(np.uint8), alt=U.alt.to_numpy().astype("S1").view(np.uint8),
                        mask=U["mask"].to_numpy().astype(np.uint16), labN=labN, refsus=refsus,
                        strains=np.array(STRAINS))
    summ = pd.DataFrame({"strain": STRAINS,
                         "sites_in_union": [int(((U["mask"].to_numpy() >> k) & 1).sum()) for k in range(len(STRAINS))],
                         "private_sites": [int((U["mask"].to_numpy() == (1 << k)).sum()) for k in range(len(STRAINS))]})
    summ.to_csv(Path(out).with_suffix(".strain_summary.tsv"), sep="\t", index=False)
    log(summ.to_string())
    log("wrote", out, "sites", len(U))


if __name__ == "__main__":
    main(*sys.argv[1:])
