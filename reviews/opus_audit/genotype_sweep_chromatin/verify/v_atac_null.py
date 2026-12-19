# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_atac_null.py
"""Null distribution for the ATAC_mut1 Bap1 test (verifier).

Question: is ATAC_mut1's Bap1 core/flank-B odds ratio (0.58 vs controls, 3.09 vs the other five
mutants) outside the locus-to-locus scatter that the same statistic shows at loci where no
genotype-specific DNA loss is expected?

Method: N random autosomal loci (seed 20261219) with the Bap1 geometry
  core = [p, p+2759); Ld = [p-10632, p-5032); R = [p+3368, p+13368)   (flank B = Ld + R)
Counting as the auditor's primary for ATAC: read 1 of proper pairs, MAPQ>=30, |TLEN| 1..2000,
midpoint assignment, collapsed on (leftmost start, |TLEN|). Loci kept when the pooled
controls give >= 100 core and >= 400 flank-B collapsed fragments (Bap1: 169 and 786).
For each kept locus: OR(mut1 vs pooled ctrl1-5), OR(mut1 vs pooled mut2-6), and the same
for every other library (leave-one-out within its label) for comparison.
Usage: python v_atac_null.py OUT.tsv N name=path ...
"""
import random
import sys
import time

import pysam

GEOM = {"core": (0, 2759), "Ld": (-10632, -5032), "R": (3368, 13368)}
CHROMS = [f"chr{i}" for i in range(1, 20)]


def count(bam, chrom, s, e):
    seen = set()
    for r in bam.fetch(chrom, max(0, s - 2000), e + 2000):
        if r.flag & 3844 or r.mapping_quality < 30 or not r.is_read1 or not r.is_proper_pair:
            continue
        tl = abs(r.template_length)
        if tl == 0 or tl > 2000:
            continue
        st = min(r.reference_start, r.next_reference_start)
        mid = st + tl // 2
        if s <= mid < e:
            seen.add((st, tl))
    return len(seen)


def main():
    out, n = sys.argv[1], int(sys.argv[2])
    libs = [a.split("=", 1) for a in sys.argv[3:]]
    bams = {k: pysam.AlignmentFile(p) for k, p in libs}
    lens = {c: bams[libs[0][0]].get_reference_length(c) for c in CHROMS}
    rnd = random.Random(20261219)
    tot = sum(lens.values())
    with open(out, "w") as f:
        f.write("locus\tchrom\tpos\tlibrary\tcore\tflankB\n")
        for i in range(n):
            x = rnd.randrange(tot)
            for c in CHROMS:
                if x < lens[c]:
                    break
                x -= lens[c]
            p = max(20000, min(x, lens[c] - 20000))
            for k, bam in bams.items():
                core = count(bam, c, p + GEOM["core"][0], p + GEOM["core"][1])
                fb = count(bam, c, p + GEOM["Ld"][0], p + GEOM["Ld"][1]) + count(bam, c, p + GEOM["R"][0], p + GEOM["R"][1])
                f.write(f"{i}\t{c}\t{p}\t{k}\t{core}\t{fb}\n")
            if i % 100 == 0:
                print(time.strftime("%H:%M:%S", time.gmtime()), i, flush=True)


if __name__ == "__main__":
    main()
