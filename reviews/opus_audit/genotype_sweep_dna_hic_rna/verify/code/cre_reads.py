# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/cre_reads.py
"""Verifier: characterise cre-matching reads from cre_stream.sh output (full FASTQ records).

For each record: spot ID, mate, flowcell/lane/tile/x/y, position on the cre ORF (by exact
22-mer anchoring, both orientations), orientation (sense = read matches the ORF strand), and
any sequence extending beyond the ORF (5' of ATG or 3' of the stop), which would carry the
transgene's own UTR/vector context. Then per library: reads, spots (fragments), distinct
fragments (by ORF coordinates of both mates), duplicates, R1/R2 orientation split.
Usage: cre_reads.py <orf fasta> <out tsv> <cre.tsv files...>
"""
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

K = 22
comp = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(comp)[::-1]


orf = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
idx = {orf[i:i + K]: i for i in range(len(orf) - K + 1)}


def place(seq):
    """Return (orientation, orf_start, orf_end, read_offset_of_orf0) using the first and last
    anchoring 22-mers; orientation '+' if the read is ORF-sense."""
    for ori, s in (("+", seq), ("-", rc(seq))):
        hits = [(j, idx[s[j:j + K]]) for j in range(len(s) - K + 1) if s[j:j + K] in idx]
        if hits:
            # consistent diagonal: read position j maps to orf position i; offset = i - j
            offs = Counter(i - j for j, i in hits)
            off, _ = offs.most_common(1)[0]
            js = [j for j, i in hits if i - j == off]
            return ori, max(0, off), min(len(orf), off + len(s)), off, s
    return None


rows = []
for f in sys.argv[3:]:
    lib, mate = re.match(r"(.+)_([12])\.cre\.tsv$", Path(f).name).groups()
    for line in open(f):
        hdr, seq, _plus, qual = line.rstrip("\n").split("\t")
        spot = hdr.split()[0].lstrip("@")
        inst = hdr.split()[1].split(":")
        p = place(seq)
        if p is None:
            rows.append(dict(library=lib, mate=mate, spot=spot, flowcell=inst[2], lane=inst[3], tile=inst[4],
                             x=inst[5], y=inst[6], ori="NA", orf_start=-1, orf_end=-1, left_extra="", right_extra="", seq=seq))
            continue
        ori, s0, e0, off, s = p
        left = s[:-off] if off < 0 else ""           # read bases before ORF base 0 (ORF-sense)
        right = s[len(orf) - off:] if off + len(s) > len(orf) else ""
        rows.append(dict(library=lib, mate=mate, spot=spot, flowcell=inst[2], lane=inst[3], tile=inst[4],
                         x=inst[5], y=inst[6], ori=ori, orf_start=s0, orf_end=e0,
                         left_extra=left, right_extra=right, seq=seq))

with open(sys.argv[2], "w") as fh:
    cols = list(rows[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

by = defaultdict(list)
for r in rows:
    by[r["library"]].append(r)
print("library\treads\tspots\tdistinct_frag\tR1_sense\tR1_anti\tR2_sense\tR2_anti\tunplaced\tflowcell:lane\ttiles\torf_range\treads_with_5prime_extra\treads_with_3prime_extra")
for lib in sorted(by):
    g = by[lib]
    spots = defaultdict(dict)
    for r in g:
        spots[r["spot"]][r["mate"]] = (r["ori"], r["orf_start"], r["orf_end"])
    frags = set()
    for sp, m in spots.items():
        frags.add(tuple(sorted((k, v[1], v[2]) for k, v in m.items())))
    o = Counter((r["mate"], r["ori"]) for r in g)
    fl = Counter(f"{r['flowcell']}:{r['lane']}" for r in g)
    tiles = len({r["tile"] for r in g})
    rng = (min(r["orf_start"] for r in g if r["orf_start"] >= 0), max(r["orf_end"] for r in g))
    print(f"{lib}\t{len(g)}\t{len(spots)}\t{len(frags)}\t{o[('1','+')]}\t{o[('1','-')]}\t{o[('2','+')]}\t{o[('2','-')]}\t"
          f"{sum(r['ori']=='NA' for r in g)}\t{dict(fl)}\t{tiles}\t{rng}\t"
          f"{sum(bool(r['left_extra']) for r in g)}\t{sum(bool(r['right_extra']) for r in g)}")
print("\nNon-ORF sequence carried by reads (ORF-sense orientation):")
for lib in sorted(by):
    for r in by[lib]:
        if r["left_extra"] and len(r["left_extra"]) >= 8:
            print(f"{lib}\t{r['spot']}/{r['mate']}\t5' of ATG ({len(r['left_extra'])} nt): {r['left_extra']}")
        if r["right_extra"] and len(r["right_extra"]) >= 8:
            print(f"{lib}\t{r['spot']}/{r['mate']}\t3' of stop ({len(r['right_extra'])} nt): {r['right_extra']}")
