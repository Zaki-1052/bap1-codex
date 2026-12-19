# research/reviews/opus_audit/rederive_me3_compartment/verify/f1_bam_counts.py
"""Verifier check for finding F1 (half-pair converter).

For two BAMs (one RING1B, one P12 H3K27me3) count, with samtools on chr1-19:
  - proper-pair read-1 records (-f 66)
  - of those, TLEN>0 and TLEN<0
  - proper-pair read-2 records (-f 130)
and compare with row counts of the converter output (work/retained/opus/fragments)
and of the polycomb full-pair parquet. Independent of the auditor's code.
Usage: python f1_bam_counts.py
"""
import subprocess
import sys
from datetime import datetime, timezone

import pyarrow.parquet as pq

SAM = "/data2/codex/work/environments/mariner_env/bin/samtools"
CHROMS = [f"chr{i}" for i in range(1, 20)]
CASES = [
    ("/data2/rs_256/workdir/aligned.aug10/sorted/sorted_260430_index_9_Bap1Math1_adult_ctrl_RING1B_S39_L002_aligned_reads.bam",
     "/data2/codex/work/retained/opus/fragments/RING1B_260430_9_ctrl.parquet",
     "/data2/codex/work/retained/polycomb/bam_fragments/Ring1Bctrl4.parquet"),
    ("/data2/rs_256/workdir/aligned.aug10/sorted/P12/sorted_H3K27me3EarlyMut2_SRR37101605_aligned_reads.bam",
     "/data2/codex/work/retained/opus/fragments/H3K27me3EarlyMut2.parquet",
     "/data2/codex/work/retained/polycomb/bam_fragments/H3K27me3EarlyMut2.parquet"),
]


def count(bam, flags, expr=None):
    cmd = [SAM, "view", "-c", "-@", "2"] + flags
    if expr:
        cmd += ["-e", expr]
    cmd += [bam] + CHROMS
    return int(subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip())


def main():
    print("start", datetime.now(timezone.utc).isoformat())
    for bam, half, full in CASES:
        r1 = count(bam, ["-f", "66"])
        r1pos = count(bam, ["-f", "66"], "tlen>0")
        r1neg = count(bam, ["-f", "66"], "tlen<0")
        r2 = count(bam, ["-f", "130"])
        nh = pq.ParquetFile(half).metadata.num_rows
        nf = pq.ParquetFile(full).metadata.num_rows
        print(bam.split("/")[-1])
        print(f"  read1 proper (-f66)={r1} tlen>0={r1pos} tlen<0={r1neg} tlen==0={r1-r1pos-r1neg} read2 proper (-f130)={r2}")
        print(f"  half parquet rows={nh} ({nh/r1:.4f} of read1; {nh/r1pos:.6f} of read1 tlen>0)")
        print(f"  full parquet rows={nf} ({nf/r1:.4f} of read1)")
        sys.stdout.flush()
    print("end", datetime.now(timezone.utc).isoformat())


if __name__ == "__main__":
    main()
