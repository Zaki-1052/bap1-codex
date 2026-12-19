# research/reviews/opus_audit/upstream/verify/code/retention_chr19.py
"""Verifier check V1 (UP1): what fraction of proper pairs does bam_fragments.py keep?

Independent of the auditor's parquets. For each of the 32 lab BAMs listed in
work/retained/opus/fragments/jobs*.txt, count on chr19 only (indexed region query):
  A  = samtools view -c -f 66 -e 'tlen>0'             (the bam_fragments.py rule)
  B  = samtools view -c -f 66                         (read-1 proper-pair records)
  C  = samtools view -c -f 2 -F 0x900 -e 'tlen>0'     (one record per proper pair, either read)
  S  = samtools view -c -f 66 -e 'flag & 0x900'       (secondary/supplementary that -f 66 would admit)
and the number of rows with ch == 19 in Opus's parquet (P).
Expected under the auditor's claim: P == A (span filter aside), A/C ~ 0.5.
Usage: python -B retention_chr19.py OUT.tsv  (runs 4 BAMs at a time)
"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
JOBDIR = Path("/data2/codex/work/retained/opus/fragments")


def count(bam, flags):
    out = subprocess.run([SAMTOOLS, "view", "-c"] + flags + [bam, "chr19"], check=True,
                         capture_output=True, text=True).stdout.strip()
    return int(out)


def one(bam, parquet):
    rec = {"bam": bam, "parquet": parquet}
    rec["A_f66_tlenpos"] = count(bam, ["-f", "66", "-e", "tlen>0"])
    rec["B_f66_all"] = count(bam, ["-f", "66"])
    rec["C_pairs_any_tlenpos"] = count(bam, ["-f", "2", "-F", "0x900", "-e", "tlen>0"])
    rec["S_f66_secsupp"] = count(bam, ["-f", "66", "-e", "flag & 0x900"])
    t = pq.read_table(JOBDIR / parquet, columns=["ch"]).column("ch").to_numpy()
    rec["P_parquet_chr19"] = int((t == 19).sum())
    rec["P_parquet_all"] = int(t.size)
    rec["A_over_C"] = rec["A_f66_tlenpos"] / rec["C_pairs_any_tlenpos"]
    rec["P_over_C"] = rec["P_parquet_chr19"] / rec["C_pairs_any_tlenpos"]
    print(rec, file=sys.stderr, flush=True)
    return rec


def main(out):
    jobs = []
    for f in sorted(JOBDIR.glob("jobs*.txt")):
        for line in f.read_text().splitlines():
            if line.strip():
                bam, parquet = line.split()
                jobs.append((bam, parquet))
    if len(jobs) != 32:
        raise SystemExit(f"expected 32 jobs, found {len(jobs)}")
    with ThreadPoolExecutor(max_workers=4) as ex:
        recs = list(ex.map(lambda j: one(*j), jobs))
    df = pd.DataFrame(recs)
    df.to_csv(out, sep="\t", index=False)
    print(df[["parquet", "A_f66_tlenpos", "B_f66_all", "C_pairs_any_tlenpos", "S_f66_secsupp",
              "P_parquet_chr19", "A_over_C", "P_over_C"]].to_string(index=False))
    print("A_over_C range", df.A_over_C.min(), df.A_over_C.max())
    print("P == A for", int((df.P_parquet_chr19 == df.A_f66_tlenpos).sum()), "of", len(df))


if __name__ == "__main__":
    main(sys.argv[1])
