# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/cre_probes.py
"""Independent cre probe set for the verifier (not the auditor's cre_kmers.txt).

Source: ENA X03453.1 (P1 cre gene). The cre open reading frame is located by searching
for the canonical start 'ATGTCCAATTTACTGACCGTACACCAAAATTTGCC' and its stop. Probes are
all 22-mers of the ORF only (no loxP, no flanking P1 DNA), both orientations. 22 bp is
shorter than the auditor's 25 bp, so every read the auditor found should be found here as
well (a superset), plus reads with shorter cre overlaps.
Writes the probe file and the ORF as FASTA for later alignment of hits.
"""
import sys
from pathlib import Path

SRC = "/data2/codex/work/retained/noncg/src/X03453.1.fa"
START = "ATGTCCAATTTACTGACCGTACACCAAAATTTGCC"
LOXP = "ATAACTTCGTATAGCATACATTATACGAAGTTAT"
K = 22
comp = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(comp)[::-1]


seq = "".join(l.strip() for l in open(SRC) if not l.startswith(">")).upper()
s = seq.find(START)
if s < 0:
    raise SystemExit("cre start not found")
stops = {"TAA", "TAG", "TGA"}
e = None
for i in range(s, len(seq) - 2, 3):
    if seq[i:i + 3] in stops:
        e = i + 3
        break
if e is None:
    raise SystemExit("no stop codon")
orf = seq[s:e]
assert LOXP not in orf and rc(LOXP) not in orf
probes = set()
for i in range(len(orf) - K + 1):
    k = orf[i:i + K]
    probes.update({k, rc(k)})
out = Path(sys.argv[1])
out.write_text("\n".join(sorted(probes)) + "\n")
Path(sys.argv[2]).write_text(f">cre_orf_X03453.1_{s+1}_{e}\n{orf}\n")
print(f"X03453.1 length {len(seq)}; cre ORF 1-based {s+1}-{e} ({len(orf)} bp, {len(orf)//3 - 1} aa); "
      f"loxP in source at {seq.find(LOXP)+1}; {len(probes)} probes of {K} bp")
