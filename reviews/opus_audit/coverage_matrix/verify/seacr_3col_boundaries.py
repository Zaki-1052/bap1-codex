# research/reviews/opus_audit/coverage_matrix/verify/seacr_3col_boundaries.py
"""Fragment class behind the two 3-column RING1B peak files (ctrl1 index_1, mut4 index_10), which
carry no SEACR signal columns and so cannot be tested on column 5.

SEACR regions are maximal stretches of non-zero bedgraph signal, so an untouched peak has zero
coverage just outside [start, end) and non-zero coverage at its first and last base, in the
fragment class that was used. For 200 random peaks per file (seed 31) count peaks whose both edges
are zero-boundaries in (a) all fragments with duplicates, (b) all fragments de-duplicated,
(c) fragments < 120 bp. A 6-column file (mut3 index_6) is the positive control.
Read only. Run:
  /data2/codex/work/environments/astra/bin/python -I seacr_3col_boundaries.py > logs/seacr_3col_boundaries.log 2>&1
"""
import datetime as dt
import random
import sys

import pysam

SORTED = "/data2/rs_256/workdir/aligned.aug10/sorted"
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles"
LIBS = ["sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads",
        "sorted_260430_index_10_Bap1Math1_adult_mut_RING1B_S40_L002_aligned_reads",
        "sorted_260810_index_6_Bap1Math1_adult_mut_RING1B_S14_aligned_reads"]
PAD = 1500


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def frags(bam, chrom, lo, hi):
    out = []
    for r in bam.fetch(chrom, lo, hi):
        if not r.is_read1 or not r.is_proper_pair or r.is_secondary or r.is_supplementary or r.mate_is_unmapped:
            continue
        L = abs(r.template_length)
        if L:
            out.append((min(r.reference_start, r.next_reference_start), L))
    return out


def cov_at(fr, pos):
    return sum(1 for a, L in fr if a <= pos < a + L)


def main():
    stamp("start")
    rng = random.Random(31)
    for lib in LIBS:
        with open(f"{PEAKS}/{lib}_treat.stringent.sort_subtracted.bed") as fh:
            peaks = [l.split("\t")[:3] for l in fh if l.strip()]
        ncol = len(open(f"{PEAKS}/{lib}_treat.stringent.sort_subtracted.bed").readline().split("\t"))
        sample = rng.sample(peaks, 200)
        bam = pysam.AlignmentFile(f"{SORTED}/{lib}.bam", threads=2)
        hits = {"all_dup": 0, "all_dedup": 0, "lt120_dup": 0}
        for c, s, e in sample:
            s, e = int(s), int(e)
            fr = frags(bam, c, max(0, s - PAD), e + PAD)
            for k, f in {"all_dup": fr, "all_dedup": list(set(fr)), "lt120_dup": [x for x in fr if x[1] < 120]}.items():
                ok = cov_at(f, s - 1) == 0 and cov_at(f, s) > 0 and cov_at(f, e - 1) > 0 and cov_at(f, e) == 0
                hits[k] += int(ok)
        bam.close()
        print(f"BOUNDARY\t{lib}\tncol={ncol}\tpeaks=200\t" + "\t".join(f"{k}={v}" for k, v in hits.items()), flush=True)
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
