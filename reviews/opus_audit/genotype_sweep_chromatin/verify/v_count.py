# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_count.py
"""Independent recount (verifier) of Bap1 floxed-core and flank fragments in lab BAMs.

Differs from the auditor's count_bam.py on purpose:
  * mates are paired by query name (both mates must be seen, both MAPQ >= 30, same chrom,
    neither secondary/supplementary/QC-fail/unmapped); the fragment is [min start, max end)
    of the two alignments, not read-1 start + |TLEN|;
  * duplicates are collapsed on (fragment start, fragment end, strand of read 1);
  * no proper-pair flag requirement (length 1..2000 instead).
Windows (0-based half-open, mm10; core from GENCODE vM25 ENSMUST00000022458 exon 6 start
31,254,033 to exon 12 end 31,256,791, 1-based):
  core  chr14:31254032-31256791
  flankA = 31243400-31253400 + 31257400-31267400
  flankB = 31243400-31249000 + 31257400-31267400 (promoter/exons 1-5 dropped)
Assignment by fragment midpoint.
Also: library-wide duplicate fraction on chr14:30-35 Mb with the same fragment definition.

Usage: python v_count.py OUT.tsv name=path [name=path ...]
"""
import sys
import time
from collections import defaultdict

import pysam

CORE = (31254032, 31256791)
LD = (31243400, 31249000)
PR = (31249000, 31253400)
RR = (31257400, 31267400)
BAD = 0x4 | 0x8 | 0x100 | 0x200 | 0x800  # unmapped, mate unmapped, secondary, supp, qcfail


def fragments(bam, chrom, s, e, pad=2500):
    """Yield (start, end, r1_reverse) for name-paired fragments overlapping [s-pad, e+pad)."""
    pend = {}
    for r in bam.fetch(chrom, max(0, s - pad), e + pad):
        if r.flag & BAD or not r.is_paired:
            continue
        q = r.query_name
        if q in pend:
            m = pend.pop(q)
            if m.mapping_quality < 30 or r.mapping_quality < 30:
                continue
            if m.reference_id != r.reference_id:
                continue
            st = min(m.reference_start, r.reference_start)
            en = max(m.reference_end, r.reference_end)
            if en - st < 1 or en - st > 2000:
                continue
            r1 = m if m.is_read1 else r
            yield st, en, r1.is_reverse
        else:
            pend[q] = r


def window_counts(bam):
    res = defaultdict(int)
    seen = defaultdict(set)
    for st, en, rv in fragments(bam, "chr14", LD[0], RR[1]):
        mid = (st + en) // 2
        for name, (a, b) in (("core", CORE), ("Ld", LD), ("pr", PR), ("R", RR)):
            if a <= mid < b:
                res["raw_" + name] += 1
                seen[name].add((st, en, rv))
    for name in ("core", "Ld", "pr", "R"):
        res["col_" + name] = len(seen[name])
    return res


def libwide_dup(bam):
    n = 0
    seen = set()
    for st, en, rv in fragments(bam, "chr14", 30_000_000, 35_000_000, pad=0):
        n += 1
        seen.add((st, en, rv))
    return n, len(seen)


def main():
    out = sys.argv[1]
    rows = []
    for arg in sys.argv[2:]:
        name, path = arg.split("=", 1)
        t0 = time.time()
        bam = pysam.AlignmentFile(path, "rb")
        r = window_counts(bam)
        n, u = libwide_dup(bam)
        row = {"library": name, **{k: r.get(k, 0) for k in
               ["raw_core", "raw_Ld", "raw_pr", "raw_R", "col_core", "col_Ld", "col_pr", "col_R"]},
               "chr14_30_35_raw": n, "chr14_30_35_col": u,
               "libwide_dup_frac": round(1 - u / n, 4) if n else float("nan"), "path": path}
        rows.append(row)
        print(time.strftime("%H:%M:%S", time.gmtime()), name, row["col_core"],
              row["col_Ld"] + row["col_R"], row["col_Ld"] + row["col_pr"] + row["col_R"],
              row["libwide_dup_frac"], round(time.time() - t0, 1), flush=True)
    keys = list(rows[0].keys())
    with open(out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for row in rows:
            f.write("\t".join(str(row[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
