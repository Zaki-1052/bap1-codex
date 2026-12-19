# research/reviews/opus_audit/coverage_matrix/verify/seacr_class_verify.py
"""Independent check of the auditor's CM2 claim (lab SEACR peaks were called on all fragments).

Differences from the auditor's seacr_class_test.py:
- other libraries (RING1B ctrl1, ctrl4 [run 260430], mut3; P12 H2AK119ub ctrl3, mut2), new seed;
- fragments are built from read 1 only (flag 64) using min(pos, mate pos) and |TLEN|, as MACS2 BAMPE does,
  instead of from the leftmost mate (TLEN > 0);
- three candidate fragment classes: all fragments with duplicates (the 'all.frag' folder),
  all fragments de-duplicated by (start, length) (the 'all.frag.dedup' folder; MACS2 default keep-dup 1),
  and fragments < 120 bp with duplicates (the '<120 bp' folder);
- tests SEACR column 5 (max signal), column 4 (AUC = sum of pileup over the peak) and column 6
  (the max-signal region must lie where the recomputed pileup reaches its maximum).
Read only. Run:
  /data2/codex/work/environments/astra/bin/python -I seacr_class_verify.py > logs/seacr_class_verify.log 2>&1
"""
import csv
import datetime as dt
import random
import sys

import numpy as np
import pysam

SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
N_PEAKS = 200
SEED = 2027
PAD = 1500


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def fragments(bam, chrom, lo, hi):
    """Read-1-based fragments overlapping [lo, hi): list of (start, length)."""
    out = []
    for r in bam.fetch(chrom, lo, hi):
        if not r.is_read1 or r.is_unmapped or r.mate_is_unmapped or not r.is_proper_pair:
            continue
        if r.is_secondary or r.is_supplementary:
            continue
        L = abs(r.template_length)
        if L == 0:
            continue
        s = min(r.reference_start, r.next_reference_start)
        out.append((s, L))
    return out


def pileup(frags, s, e):
    """Fragment coverage over [s, e) via a difference array."""
    d = np.zeros(e - s + 1, dtype=np.int64)
    for a, L in frags:
        b = a + L
        a2, b2 = max(a, s), min(b, e)
        if b2 <= a2:
            continue
        d[a2 - s] += 1
        d[b2 - s] -= 1
    return np.cumsum(d)[:-1]


def main():
    stamp("start")
    jobs = []
    for sheet, ids in [("Ring1B_instance.csv", {"ctrl1", "ctrl4", "mut3"}),
                       ("P12_K119ubsamples_instance.csv", {"ctrl3", "mut2"})]:
        with open(f"{SHEETS}/{sheet}", newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if r["SampleID"] in ids:
                    jobs.append((sheet, r["SampleID"], r["bamReads"].strip(), r["Peaks"].strip()))
    rng = random.Random(SEED)
    for sheet, sid, bam_path, peak_path in jobs:
        with open(peak_path) as fh:
            peaks = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
        peaks = [p for p in peaks if len(p) >= 6]
        sample = rng.sample(peaks, min(N_PEAKS, len(peaks)))
        bam = pysam.AlignmentFile(bam_path, threads=2)
        tally = {k: {"max": 0, "auc": 0, "pos": 0} for k in ("all_dup", "all_dedup", "lt120_dup")}
        n = 0
        for p in sample:
            chrom, s, e = p[0], int(p[1]), int(p[2])
            auc, mx = float(p[3]), float(p[4])
            reg = p[5]  # chr:a-b
            ra, rb = (int(x) for x in reg.split(":")[1].split("-"))
            if chrom not in bam.references:
                continue
            fr = fragments(bam, chrom, max(0, s - PAD), e + PAD)
            classes = {
                "all_dup": fr,
                "all_dedup": list(set(fr)),
                "lt120_dup": [f for f in fr if f[1] < 120],
            }
            n += 1
            for k, frs in classes.items():
                cov = pileup(frs, s, e)
                tally[k]["max"] += int(cov.max() == round(mx))
                tally[k]["auc"] += int(cov.sum() == round(auc))
                # max-signal region: coverage inside [ra, rb) should equal the peak maximum
                ia, ib = max(ra, s) - s, min(rb, e) - s
                tally[k]["pos"] += int(ib > ia and cov[ia:ib].min() == cov.max())
        bam.close()
        line = "\t".join(f"{k}:max={v['max']},auc={v['auc']},maxregion={v['pos']}" for k, v in tally.items())
        print(f"SEACR_VERIFY\t{sheet}\t{sid}\tpeaks_tested={n}\t{line}\tbam={bam_path.split('/')[-1]}", flush=True)
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
