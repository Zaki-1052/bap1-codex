# research/reviews/opus_audit/ring1b_propagation/verify/code/count_peaks_bam.py
"""Independent verifier recount of the eight adult RING1B CUT&RUN libraries.

Reads the lab BAMs directly with pysam (not DiffBind, not the parquet fragment tables the auditor used).
A fragment is a properly paired, primary, non-supplementary read pair; it is represented by its leftmost
mate (template_length > 0), spanning [reference_start, reference_start + template_length).
MAPQ filter: leftmost mate MAPQ >= MINQ and, if the MQ tag is present, mate MAPQ >= MINQ.

Outputs (one TSV per library) for the 17,175 peaks of the lab 3rep DiffBind result:
  frag_all   fragments overlapping the peak (any overlap), duplicates kept
  frag_dedup unique (start, template_length) fragments overlapping the peak
Plus the Bap1 floxed core / flank counts by fragment midpoint (MAPQ>=30), duplicates kept and collapsed,
using the windows of settle_ctrl3 (core chr14:31,254,033-31,256,791 1-based; flanks 0-based half-open
[31,243,400, 31,253,400) and [31,257,400, 31,267,400)).

Usage: python count_peaks_bam.py <library_label> <bam> <outdir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

PEAKS = "/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results.txt"
MINQ_PEAK = 15
MINQ_CORE = 30
CORE = (31254033 - 1, 31256791)
FLANKS = [(31253400 - 10000, 31253400), (31257400, 31257400 + 10000)]


def frag_ok(r, minq):
    if (not r.is_paired) or (not r.is_proper_pair) or r.is_secondary or r.is_supplementary or r.is_unmapped:
        return False
    if r.template_length <= 0:
        return False
    if r.mapping_quality < minq:
        return False
    if r.has_tag("MQ") and r.get_tag("MQ") < minq:
        return False
    return True


def peak_counts(bam, peaks):
    out_all = np.zeros(len(peaks), dtype=np.int64)
    out_dd = np.zeros(len(peaks), dtype=np.int64)
    for i, (ch, s1, e1) in enumerate(zip(peaks.seqnames, peaks.start, peaks.end)):
        s0, e0 = int(s1) - 1, int(e1)  # DiffBind start is 1-based
        seen = set()
        n = 0
        for r in bam.fetch(ch, max(0, s0 - 2000), e0):
            if not frag_ok(r, MINQ_PEAK):
                continue
            a = r.reference_start
            b = a + r.template_length
            if a < e0 and b > s0:
                n += 1
                seen.add((a, r.template_length))
        out_all[i] = n
        out_dd[i] = len(seen)
    return out_all, out_dd


def core_counts(bam):
    res = {}
    frags = []
    for r in bam.fetch("chr14", 31_230_000, 31_280_000):
        if not frag_ok(r, MINQ_CORE):
            continue
        frags.append((r.reference_start, r.template_length))
    f = pd.DataFrame(frags, columns=["left", "tlen"])
    for tag, x in [("all", f), ("dedup", f.drop_duplicates())]:
        mid = x.left + x.tlen // 2
        res[f"core_{tag}"] = int(((mid >= CORE[0]) & (mid < CORE[1])).sum())
        res[f"flank_{tag}"] = int(sum(((mid >= a) & (mid < b)).sum() for a, b in FLANKS))
    return res


def main():
    lab, bampath, outdir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    outdir.mkdir(parents=True, exist_ok=True)
    peaks = pd.read_csv(PEAKS, sep="\t")
    bam = pysam.AlignmentFile(bampath, "rb")
    # library size: mapped reads from the index / 2 (fragments); only ratios matter
    mapped = sum(s.mapped for s in bam.get_index_statistics())
    cc = core_counts(bam)
    a, d = peak_counts(bam, peaks)
    pd.DataFrame({"seqnames": peaks.seqnames, "start": peaks.start, "end": peaks.end,
                  "frag_all": a, "frag_dedup": d}).to_csv(outdir / f"{lab}_peaks.tsv.gz", sep="\t", index=False)
    cc.update({"library": lab, "bam": bampath, "mapped_reads": mapped})
    pd.DataFrame([cc]).to_csv(outdir / f"{lab}_core.tsv", sep="\t", index=False)
    print(cc)


if __name__ == "__main__":
    main()
