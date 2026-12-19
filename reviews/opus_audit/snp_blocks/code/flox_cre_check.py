# research/reviews/opus_audit/snp_blocks/code/flox_cre_check.py
"""Transgene and floxed-Bap1 read evidence in the unmapped reads of the adult ATAC BAMs.

Only the ATAC BAMs retain unmapped records (RING1B and STAR BAMs on EC2 do not). For each library, read
sequences of the unplaced unmapped records ('*') are scanned with grep -F (C speed) for:
  cre   : 25-mers every 50 bp from the P1 cre region of X03453.1 (positions 301-1500, both strands;
          the P1 loxP at 34-67 is excluded).
  loxP  : ATAACTTCGTATAGCATACAT or its reverse complement.
  FRT   : GAAGTTCCTATTCTCTAGAAA or its reverse complement.
loxP- and FRT-containing reads are then checked in Python for any 20-mer of mm10 (full FASTA)
chr14:31,230,000-31,275,000 (Bap1 +/- ~20 kb), either strand, which places the site at the Bap1 locus.
Usage: python flox_cre_check.py <libraries.tsv> <out.tsv>
"""
import subprocess, sys, time
import pandas as pd
import pysam

S = "/data2/codex/work/environments/mariner_env/bin/samtools"
CRE = "/data2/codex/work/scratch/opus/spike/refs/X03453.1.fa"
FULL = "/data2/codex/work/reference_data/mm10_full/mm10.fa"
LOXP = ["ATAACTTCGTATAGCATACAT", "ATGTATGCTATACGAAGTTAT"]
FRT = ["GAAGTTCCTATTCTCTAGAAA", "TTTCTAGAGAATAGGAACTTC"]
W = "/data2/codex/work/scratch/opus_audit/snp_blocks/flox"


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def main(libs, out):
    seq = "".join(l.strip() for l in open(CRE) if not l.startswith(">"))
    kmers = []
    for p in range(300, 1476, 50):
        k = seq[p:p + 25]
        kmers += [k, rc(k)]
    open(f"{W}/cre_kmers.txt", "w").write("\n".join(kmers) + "\n")
    open(f"{W}/site_kmers.txt", "w").write("\n".join(LOXP + FRT) + "\n")
    bap = pysam.FastaFile(FULL).fetch("chr14", 31_230_000, 31_275_000).upper()
    bk = set()
    for i in range(len(bap) - 19):
        k = bap[i:i + 20]
        if "N" not in k:
            bk.add(k)
            bk.add(rc(k))
    L = pd.read_csv(libs, sep="\t")
    rows = []
    for r in L[L.assay == "ATAC"].itertuples():
        t0 = time.time()
        p1 = subprocess.Popen([S, "view", "-@", "2", r.bam, "*"], stdout=subprocess.PIPE)
        p2 = subprocess.Popen(["cut", "-f10"], stdin=p1.stdout, stdout=subprocess.PIPE)
        p1.stdout.close()
        seqs = open(f"{W}/{r.lib}.unmapped.txt", "wb")
        n = 0
        for line in p2.stdout:
            seqs.write(line)
            n += 1
        seqs.close()
        if p2.wait() != 0 or p1.wait() != 0:
            raise RuntimeError(f"samtools failed on {r.bam}")
        cre = subprocess.run(["grep", "-c", "-F", "-f", f"{W}/cre_kmers.txt", f"{W}/{r.lib}.unmapped.txt"],
                             capture_output=True, text=True)
        hits = subprocess.run(["grep", "-F", "-f", f"{W}/site_kmers.txt", f"{W}/{r.lib}.unmapped.txt"],
                              capture_output=True, text=True).stdout.split()
        lox = [h for h in hits if any(x in h for x in LOXP)]
        frt = [h for h in hits if any(x in h for x in FRT)]

        def at_bap1(rs):
            return sum(1 for h in rs if any(h[i:i + 20] in bk for i in range(len(h) - 19)))
        rows.append(dict(lib=r.lib, genotype=r.genotype, unmapped_reads=n, cre_reads=int(cre.stdout.strip() or 0),
                         cre_per_million_unmapped=int(cre.stdout.strip() or 0) / n * 1e6,
                         loxp_reads=len(lox), loxp_reads_with_bap1_flank=at_bap1(lox),
                         frt_reads=len(frt), frt_reads_with_bap1_flank=at_bap1(frt)))
        print(time.strftime("%H:%M:%S"), rows[-1], round(time.time() - t0), "s", flush=True)
        subprocess.run(["truncate", "-s", "0", f"{W}/{r.lib}.unmapped.txt"], check=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False, float_format="%.4g")


if __name__ == "__main__":
    main(*sys.argv[1:])
