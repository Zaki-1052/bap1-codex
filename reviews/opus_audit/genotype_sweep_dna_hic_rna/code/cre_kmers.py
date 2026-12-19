# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/cre_kmers.py
"""25-mers of the P1 cre gene (ENA X03453.1, the sequence the spike analysis used to find
transgene reads), both orientations, excluding every k-mer that overlaps the loxP site at the
start of X03453.1 (the floxed Bap1 allele carries loxP in all labelled controls too, so loxP
k-mers would match intronic RNA of control animals)."""
from pathlib import Path
import sys
SRC = "/data2/codex/work/retained/noncg/src/X03453.1.fa"
LOXP = "ATAACTTCGTATAGCATACATTATACGAAGTTAT"
K = 25
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]  # noqa: E731
seq = "".join(l.strip() for l in open(SRC) if not l.startswith(">")).upper()
hits = [i for i in range(len(seq)) if seq.startswith(LOXP, i)] + \
       [i for i in range(len(seq)) if seq.startswith(rc(LOXP), i)]
print("loxP occurrences at", hits)
bad = set()
for h in hits:
    bad.update(range(h - K + 1, h + len(LOXP)))
km = set()
for i in range(len(seq) - K + 1):
    if i in bad:
        continue
    k = seq[i:i + K]
    if set(k) <= set("ACGT"):
        km.update({k, rc(k)})
Path(sys.argv[1]).write_text("\n".join(sorted(km)) + "\n")
print(len(seq), "bp;", len(km), "k-mers kept")
