# research/reviews/opus_redteam/code/mismatch_bins.py
"""Genotype-linked strain background test (claim 3).

For each subsampled mouse BAM (aligned by the spike pipeline to full UCSC mm10, which is C57BL/6J),
count per 1 Mb bin: aligned bases with base quality >= 30 and mismatches against the reference at
such bases (N excluded, 3 bases trimmed from each read end), using only proper pairs with MAPQ >= 30.
A homozygous non-B6 haplotype (e.g. a congenic interval carried with the Math1-Cre transgene or the
floxed Bap1 allele) raises the mismatch rate several-fold over sequencing error in every mutant but no
control. Output: one TSV per BAM with chrom, mb, bases, mism.
Usage: python mismatch_bins.py <bam> <out.tsv>
"""
import sys
import numpy as np
import pysam

MB = 1_000_000
TRIM = 3
MINQ = 30


def main(bam_path, out_path):
    bam = pysam.AlignmentFile(bam_path, "rb", check_sq=False)
    names = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
    lens = {sq["SN"]: sq["LN"] for sq in bam.header["SQ"]}
    tid = {bam.get_tid(c): c for c in names}
    bases = {c: np.zeros(lens[c] // MB + 1, np.int64) for c in names}
    mism = {c: np.zeros(lens[c] // MB + 1, np.int64) for c in names}
    n = 0
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.mapping_quality < MINQ or r.is_secondary or r.is_supplementary:
            continue
        c = tid.get(r.reference_id)
        if c is None:
            continue
        q = np.asarray(r.query_qualities)
        seq = r.query_sequence
        L = len(seq)
        pairs = r.get_aligned_pairs(matches_only=True, with_seq=True)
        b = 0
        m = 0
        for qp, rp, rb in pairs:
            if qp < TRIM or qp >= L - TRIM or q[qp] < MINQ:
                continue
            base = seq[qp]
            if base == "N":
                continue
            b += 1
            if rb.islower():
                m += 1
        k = r.reference_start // MB
        bases[c][k] += b
        mism[c][k] += m
        n += 1
    with open(out_path, "w") as fh:
        fh.write("chrom\tmb\tbases\tmism\n")
        for c in names:
            for k in range(bases[c].size):
                fh.write(f"{c}\t{k}\t{bases[c][k]}\t{mism[c][k]}\n")
    print(bam_path, "reads used", n, file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
