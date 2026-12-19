# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/rna_kmers.py
"""Build fixed-string k-mer patterns for Bap1 exon and junction detection in raw RNA reads.

Purpose: the P11/P12 nuclear RNA libraries have no retained BAMs or FASTQs on EC2, and
Salmon cannot report the exon 5->13 junction that the floxed allele produces after Cre
recombination. Streaming the public FASTQs through `grep -F -f patterns` keeps only reads
that contain a Bap1 exon or junction 25-mer; classify_rna_hits.py then counts them.

Transcript: GENCODE vM10 ENSMUST00000022458.10 (the transcript Astra used for the adult
BAM check), sequence from the unmasked UCSC mm10 FASTA.

Features:
  exon_N       all 25-mers lying wholly inside exon N (both orientations)
  junc_a_b     25-mers spanning the a|b exon boundary with >= 8 bases on each side
               (canonical 4|5, 5|6, 12|13, 13|14 and the recombination-specific 5|13)
A k-mer that maps to more than one feature, or a junction k-mer that also occurs in the
Bap1 genomic sequence (gene +/- 20 kb, both strands), is dropped. Exon k-mers are kept even
if they also occur in genomic sequence of the gene (they do by definition).
"""
import argparse
import re
from pathlib import Path

import pysam

K = 25
MIN_SIDE = 8
TX = "ENSMUST00000022458.10"
JUNCTIONS = [(4, 5), (5, 6), (12, 13), (13, 14), (5, 13)]
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gtf", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    exons = {}
    with open(a.gtf) as fh:
        for line in fh:
            if f'transcript_id "{TX}"' not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon":
                continue
            n = int(re.search(r"exon_number (\d+);", f[8]).group(1))
            exons[n] = (f[0], int(f[3]) - 1, int(f[4]), f[6])   # 0-based half-open
    assert sorted(exons) == list(range(1, 18)), sorted(exons)
    assert {e[0] for e in exons.values()} == {"chr14"} and {e[3] for e in exons.values()} == {"+"}
    fa = pysam.FastaFile(a.fasta)
    seq = {n: fa.fetch("chr14", s, e).upper() for n, (_, s, e, _) in exons.items()}
    gene_lo, gene_hi = exons[1][1] - 20000, exons[17][2] + 20000
    genomic = fa.fetch("chr14", gene_lo, gene_hi).upper()
    genomic_both = genomic + "N" + rc(genomic)

    kmap = {}   # kmer -> set(features)

    def add(kmer, feat):
        if "N" in kmer:
            return
        for km, ori in ((kmer, "+"), (rc(kmer), "-")):
            kmap.setdefault(km, set()).add(feat)

    for n, s in seq.items():
        for i in range(len(s) - K + 1):
            add(s[i:i + K], f"exon_{n}")
    junction_kmers = set()
    for x, y in JUNCTIONS:
        left, right = seq[x][-(K - MIN_SIDE):], seq[y][:K - MIN_SIDE]
        joined = left + right
        b = len(left)
        for i in range(len(joined) - K + 1):
            if b - i >= MIN_SIDE and (i + K) - b >= MIN_SIDE:
                km = joined[i:i + K]
                add(km, f"junc_{x}_{y}")
                junction_kmers.update({km, rc(km)})
    rows, dropped_multi, dropped_genomic = [], 0, 0
    for km, feats in sorted(kmap.items()):
        if len(feats) > 1:
            dropped_multi += 1
            continue
        feat = next(iter(feats))
        if feat.startswith("junc") and km in genomic_both:
            dropped_genomic += 1
            continue
        rows.append((km, feat))
    a.out.mkdir(parents=True, exist_ok=True)
    with open(a.out / "bap1_kmers.txt", "w") as fh:
        for km, _ in rows:
            fh.write(km + "\n")
    with open(a.out / "bap1_kmer_map.tsv", "w") as fh:
        fh.write("kmer\tfeature\n")
        for km, feat in rows:
            fh.write(f"{km}\t{feat}\n")
    with open(a.out / "bap1_exons_vM10.tsv", "w") as fh:
        fh.write("exon\tchrom\tstart0\tend\tlength\tkmers_per_orientation\n")
        for n, (c, s, e, _) in sorted(exons.items()):
            nk = sum(1 for _, f in rows if f == f"exon_{n}") // 2
            fh.write(f"{n}\t{c}\t{s}\t{e}\t{e - s}\t{nk}\n")
    counts = {}
    for _, f in rows:
        counts[f] = counts.get(f, 0) + 1
    print(f"patterns kept {len(rows)}; dropped multi-feature {dropped_multi}; "
          f"dropped junction k-mers found in genomic sequence {dropped_genomic}")
    for f in sorted(counts, key=lambda z: (z.split('_')[0], [int(t) for t in z.split('_')[1:]])):
        print(f, counts[f])


if __name__ == "__main__":
    main()
