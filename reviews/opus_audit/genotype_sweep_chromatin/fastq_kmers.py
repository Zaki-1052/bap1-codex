# research/reviews/opus_audit/genotype_sweep_chromatin/fastq_kmers.py
"""Build the k-mer prefilter for the 260812 FASTQs (no alignment exists on EC2).

32-mers sampled every STEP bases from the readable (non-N) sequence of the lab's hard-masked
mm10 in: Bap1 core + flank windows (count_bam.WIN core/Ldist/prom/R, step 8), a chrY short-arm
segment for sex (chrY:700,000-1,400,000, step 32) and P1 cre (X03453.1, step 4), both strands.
A read of >=47 genomic bases inside a window contains at least one sampled k-mer at step 16
(>=39 at step 8). Prefiltered pairs are realigned to the full lab Bowtie 2 index
(fastq_realign.sh), so the k-mers only need sensitivity; specificity comes from MAPQ>=30.
Writes scratch kmers.txt (grep -F patterns) and kmer_sets.tsv (k-mer -> set) for classification.
"""
from pathlib import Path

LAB_FASTA = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
CRE = Path("/data2/codex/work/scratch/opus/spike/refs/X03453.1.fa")
SCR = Path("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin")
K = 32
REGIONS = [("bap1", "chr14", 31243400, 31267400, 8), ("chrY", "chrY", 700000, 1400000, 32)]
COMP = str.maketrans("ACGTN", "TGCAN")


def fetch(chrom, s, e):
    fai = {l.split("\t")[0]: list(map(int, l.split("\t")[1:5])) for l in open(str(LAB_FASTA) + ".fai")}
    length, offset, lb, lw = fai[chrom]
    with open(LAB_FASTA, "rb") as fh:
        first = offset + (s // lb) * lw + s % lb
        last = offset + ((e - 1) // lb) * lw + (e - 1) % lb
        fh.seek(first)
        raw = fh.read(last - first + 1).replace(b"\n", b"").decode().upper()
    assert len(raw) == e - s
    return raw


def kmers(seq, step):
    out = []
    for i in range(0, len(seq) - K + 1, step):
        k = seq[i:i + K]
        if "N" not in k:
            out.append(k)
    return out


def main():
    SCR.mkdir(parents=True, exist_ok=True)
    sets = {}
    for name, chrom, s, e, step in REGIONS:
        for k in kmers(fetch(chrom, s, e), step):
            sets[k] = name
    cre = "".join(l.strip() for l in open(CRE) if not l.startswith(">")).upper()
    for k in kmers(cre, 4):
        sets[k] = "cre"
    pats = set()
    with open(SCR / "kmer_sets.tsv", "w") as fh:
        for k, n in sets.items():
            rc = k.translate(COMP)[::-1]
            pats.update([k, rc])
            fh.write(f"{k}\t{n}\n{rc}\t{n}\n")
    (SCR / "kmers.txt").write_text("\n".join(sorted(pats)) + "\n")
    from collections import Counter
    print("k-mers per set (one strand):", Counter(sets.values()), "patterns:", len(pats))


if __name__ == "__main__":
    main()
