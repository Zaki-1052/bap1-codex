# research/reviews/opus_audit/genotype_sweep_chromatin/loxp_classify.py
"""Classify every loxP-bearing read near Bap1 by the genomic sequence on each side of the loxP.

Reads: every BAM listed in loxp_probe.tsv; reads (including unmapped mates placed at their
partner's position) in chr14:31,250,000-31,260,000 containing a loxP arm (ATAACTTCGTATA or
TATACGAAGTTAT) on either strand. For each read, the sequence left of the first arm and right of
the last arm is located in the lab mm10 reference chr14:31,248,000-31,262,000 by exact 16-mer
search (any 16-mer of the flank, both strands). Configuration:
  fl_intron5   both flanks in intron 5 (31,253,575-31,254,033)
  fl_intron12  both flanks in intron 12 (31,256,791-31,257,289)
  delta        one flank in intron 5, the other in intron 12 (recombined allele junction)
  one_side     only one flank locatable (read ends inside or next to loxP)
  other        flanks elsewhere / not locatable
Flanks are given generous margins (+-300 bp) around the introns because the exact loxP positions
are not documented here."""
import sys
import time
from pathlib import Path

import pandas as pd
import pysam

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
from fastq_kmers import fetch  # noqa: E402

W0, W1 = 31248000, 31262000
REF = fetch("chr14", W0, W1)
COMP = str.maketrans("ACGTN", "TGCAN")
RC = REF.translate(COMP)[::-1]
ARMS = ("ATAACTTCGTATA", "TATACGAAGTTAT")
K = 16
I5 = (31253575 - 300, 31254033 + 300)
I12 = (31256791 - 300, 31257289 + 300)


def locate(flank):
    """Genomic position (and strand) of the first 16-mer of flank found in the reference window."""
    for i in range(0, max(0, len(flank) - K + 1)):
        k = flank[i:i + K]
        p = REF.find(k)
        if p >= 0 and REF.find(k, p + 1) < 0:
            return W0 + p, "+"
        p = RC.find(k)
        if p >= 0 and RC.find(k, p + 1) < 0:
            return W1 - p - K, "-"
    return None, None


def region(pos):
    if pos is None:
        return None
    if I5[0] <= pos <= I5[1]:
        return "i5"
    if I12[0] <= pos <= I12[1]:
        return "i12"
    return "elsewhere"


def classify(seq):
    starts = [seq.find(a) for a in ARMS if a in seq]
    ends = [seq.rfind(a) + len(a) for a in ARMS if a in seq]
    s, e = min(starts), max(ends)
    left, right = seq[:s], seq[e:]
    lp, ls = locate(left[::-1][:60][::-1]) if len(left) >= K else (None, None)
    rp, rs = locate(right[:60]) if len(right) >= K else (None, None)
    a, b = region(lp), region(rp)
    if a and b:
        if a == b == "i5":
            c = "fl_intron5"
        elif a == b == "i12":
            c = "fl_intron12"
        elif {a, b} == {"i5", "i12"}:
            c = "delta"
        else:
            c = "other"
    elif a or b:
        c = "one_side_" + (a or b)
    else:
        c = "other"
    return c, len(left), len(right), lp, rp


def main():
    probe = pd.read_csv(OUT / "loxp_probe.tsv", sep="\t")
    probe = probe[probe.get("loxp_arm_reads", 0).fillna(0) > 0]
    rows = []
    for r in probe.itertuples():
        bam = pysam.AlignmentFile(r.path)
        for a in bam.fetch("chr14", 31250000, 31260000):
            if a.is_secondary or a.is_supplementary:
                continue
            s = a.query_sequence or ""
            if not any(x in s for x in ARMS):
                continue
            c, nl, nr, lp, rp = classify(s)
            rows.append({"library": r.library, "read": a.query_name, "unmapped": a.is_unmapped,
                         "placed_at": a.reference_start, "config": c, "left_len": nl, "right_len": nr,
                         "left_pos": lp, "right_pos": rp, "seq": s})
    df = pd.DataFrame(rows).drop_duplicates(["library", "read", "seq"])
    df.to_csv(OUT / "loxp_reads.tsv", sep="\t", index=False)
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
    pd.set_option("display.width", 220)
    print(df.drop(columns=["seq", "read"]).to_string(index=False))
    print(pd.crosstab(df.library, df.config).to_string())


if __name__ == "__main__":
    main()
