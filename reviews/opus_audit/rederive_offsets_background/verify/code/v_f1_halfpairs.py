# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_f1_halfpairs.py
"""Verifier check of finding F1 (half-pair parquets).
For a few lab BAMs used by research/code/opus/bam_fragments.py, count on chr19 and chr18:
  n_f66      records with flags 0x2 and 0x40 (proper pair, read 1)  -> one record per proper pair
  n_tlen_pos those with TLEN > 0 (what bam_fragments.py keeps)
  n_tlen_neg those with TLEN < 0
and compare with the rows of the parquet on the same chromosome.
Also counts read-1 strand among TLEN>0 rows to show that TLEN>0 == read 1 is leftmost (forward)."""
import subprocess, sys, time
import numpy as np, pyarrow.parquet as pq
SAM = "/data2/codex/work/environments/mariner_env/bin/samtools"
JOBS = [l.split() for f in ("/data2/codex/work/retained/opus/fragments/jobs.txt",
                            "/data2/codex/work/retained/opus/fragments/jobs2.txt")
        for l in open(f) if l.strip()]
PICK = ["H2AK119ubEarlyMut4.parquet", "H3K27acEarlyCtrl3.parquet", "RING1B_260430_9_ctrl.parquet"]
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
print("library\tchrom\tn_f66\tn_tlen_pos\tn_tlen_neg\tn_tlen0\tpos_and_read1_forward\tparquet_rows\tparquet/n_f66\tparquet/n_tlen_pos")
for bam, name in JOBS:
    if name not in PICK:
        continue
    pqrows = pq.read_table(f"/data2/codex/work/retained/opus/fragments/{name}", columns=["ch"]).column("ch").to_numpy()
    for chrom, chn in (("chr19", 19), ("chr18", 18)):
        p = subprocess.run([SAM, "view", "-f", "66", bam, chrom], capture_output=True, text=True, check=True)
        flag = []; tlen = []
        for line in p.stdout.splitlines():
            f = line.split("\t", 9)
            flag.append(int(f[1])); tlen.append(int(f[8]))
        flag = np.array(flag); tlen = np.array(tlen)
        fwd = (flag & 16) == 0
        n_pq = int((pqrows == chn).sum())
        print(f"{name}\t{chrom}\t{tlen.size}\t{(tlen>0).sum()}\t{(tlen<0).sum()}\t{(tlen==0).sum()}\t{(fwd&(tlen>0)).sum()}\t{n_pq}\t{n_pq/tlen.size:.4f}\t{n_pq/max((tlen>0).sum(),1):.4f}", flush=True)
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
