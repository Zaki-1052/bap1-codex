# research/reviews/opus_audit/coverage_matrix/seacr_class_test.py
"""Which fragment class produced a lab SEACR peak file?

SEACR column 5 is the maximum of the integer MACS2 fragment pileup inside the peak. For a library whose
BAM is on EC2, recompute that maximum from (a) all properly paired fragments and (b) fragments shorter
than 120 bp (the lab's filter_below.awk keeps TLEN^2 < 120^2), counting duplicates (--keep-dup all), and
compare with column 5. Read only.
Run: /data2/codex/work/environments/astra/bin/python -I seacr_class_test.py > logs/seacr_class_test.log 2>&1
"""
import csv
import datetime as dt
import random
import sys

import numpy as np
import pysam

SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
N_PEAKS = 300
SEED = 11


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def max_pileups(bam, chrom, start, end):
    """Max fragment coverage in [start, end) for all fragments and for fragments < 120 bp."""
    lo = max(0, start - 1000)
    cov_all = np.zeros(end - lo + 1000, dtype=np.int32)
    cov_small = np.zeros_like(cov_all)
    for r in bam.fetch(chrom, lo, end):
        if r.is_unmapped or r.mate_is_unmapped or not r.is_proper_pair or r.template_length <= 0:
            continue
        s = r.reference_start
        e = s + r.template_length
        a, b = max(s, lo) - lo, min(e, end + 1000) - lo
        if b <= a:
            continue
        cov_all[a:b] += 1
        if r.template_length < 120:
            cov_small[a:b] += 1
    i0, i1 = start - lo, end - lo
    return int(cov_all[i0:i1].max()), int(cov_small[i0:i1].max())


def main():
    stamp("start")
    jobs = []
    for sheet, ids in [("Ring1B_instance.csv", {"ctrl2", "mut1"}), ("P12_K119ubsamples_instance.csv", {"ctrl1", "mut3"})]:
        with open(f"{SHEETS}/{sheet}", newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if r["SampleID"] in ids:
                    jobs.append((sheet, r["SampleID"], r["bamReads"].strip(), r["Peaks"].strip()))
    rng = random.Random(SEED)
    for sheet, sid, bam_path, peak_path in jobs:
        with open(peak_path) as fh:
            peaks = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
        peaks = [p for p in peaks if len(p) >= 5 and p[0] not in ("chrM",)]
        sample = rng.sample(peaks, min(N_PEAKS, len(peaks)))
        bam = pysam.AlignmentFile(bam_path, threads=2)
        eq_all = eq_small = 0
        ratio_all, ratio_small = [], []
        for p in sample:
            chrom, s, e, mx = p[0], int(p[1]), int(p[2]), float(p[4])
            if chrom not in bam.references:
                continue
            a, sm = max_pileups(bam, chrom, s, e)
            eq_all += int(a == round(mx))
            eq_small += int(sm == round(mx))
            ratio_all.append(a / mx if mx else np.nan)
            ratio_small.append(sm / mx if mx else np.nan)
        bam.close()
        print(f"SEACR_CLASS\t{sheet}\t{sid}\tpeaks_tested={len(ratio_all)}\texact_match_all_fragments={eq_all}\t"
              f"exact_match_lt120={eq_small}\tmedian_ratio_all={np.nanmedian(ratio_all):.3f}\tmedian_ratio_lt120={np.nanmedian(ratio_small):.3f}\t"
              f"bam={bam_path.split('/')[-1]}\tpeaks={peak_path.split('/')[-1]}")
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
