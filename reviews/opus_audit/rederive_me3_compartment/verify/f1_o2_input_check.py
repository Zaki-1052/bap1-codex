# research/reviews/opus_audit/rederive_me3_compartment/verify/f1_o2_input_check.py
"""Confirm that an O2 input (P12 H2AK119ub, work/retained/opus/fragments) is also a half-pair file:
compare its row count with samtools counts of read-1 proper-pair records with TLEN>0 on chr1-19.
Usage: python f1_o2_input_check.py
"""
import subprocess
from datetime import datetime, timezone
import pyarrow.parquet as pq
SAM = "/data2/codex/work/environments/mariner_env/bin/samtools"
CH = [f"chr{i}" for i in range(1, 20)]
BAM = "/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam"
PQ = "/data2/codex/work/retained/opus/fragments/H2AK119ubEarlyMut4.parquet"
print("start", datetime.now(timezone.utc).isoformat())
c = lambda extra: int(subprocess.run([SAM, "view", "-c", "-@", "2", "-f", "66"] + extra + [BAM] + CH, check=True, capture_output=True, text=True).stdout)
r1, pos = c([]), c(["-e", "tlen>0"])
n = pq.ParquetFile(PQ).metadata.num_rows
print(f"read1 proper={r1} tlen>0={pos} parquet rows={n} rows/read1={n/r1:.4f} rows/tlen>0={n/pos:.6f}")
print("end", datetime.now(timezone.utc).isoformat())
