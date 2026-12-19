# research/reviews/opus_audit/upstream/verify/code/fullpair_extract.py
"""Verifier check V3a (UP1): extract one fragment per proper pair from the P12 lab BAMs.

Independent of bam_fragments.py and of the auditor's full-pair reference files.
Rule: samtools view -f 2 -F 0x900 -e 'tlen>0' (primary records of proper pairs whose read is the
leftmost mate; exactly one per pair whichever read is leftmost), chr1-19.
Fragment: left = POS-1 (0-based), span = TLEN, mapq = MAPQ of the leftmost mate
(neither read-1-only as in bam_fragments.py nor the pair minimum as in Astra's public route).
Same output columns as the retained parquets: ch (uint8), left (uint32), span (uint16), mapq (uint8).
Usage: python -B fullpair_extract.py BAM OUT.parquet
"""
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
CHR = {f"chr{i}": i for i in range(1, 20)}


def main(bam, out):
    cmd = [SAMTOOLS, "view", "-f", "2", "-F", "0x900", "-e", "tlen>0", bam] + list(CHR)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    cut = subprocess.Popen(["cut", "-f", "3,4,5,9"], stdin=p.stdout, stdout=subprocess.PIPE, text=True,
                           bufsize=1 << 20)
    parts = []
    for ch in pd.read_csv(cut.stdout, sep="\t", header=None, names=["chrom", "pos", "mapq", "tlen"],
                          chunksize=5_000_000, dtype={"chrom": str, "pos": np.int64, "mapq": np.int64,
                                                      "tlen": np.int64}):
        if (ch.tlen <= 0).any() or (ch.tlen >= 65535).any():
            raise SystemExit(f"unexpected TLEN in {bam}: min {ch.tlen.min()} max {ch.tlen.max()}")
        bad = ~ch.chrom.isin(CHR)
        if bad.any():
            raise SystemExit(f"non-autosomal record returned for {bam}: {ch.chrom[bad].iloc[0]}")
        parts.append(pd.DataFrame({"ch": ch.chrom.map(CHR).astype(np.uint8),
                                   "left": (ch.pos - 1).astype(np.uint32),
                                   "span": ch.tlen.astype(np.uint16),
                                   "mapq": ch.mapq.astype(np.uint8)}))
    if p.wait() != 0 or cut.wait() != 0:
        raise SystemExit(f"samtools failed on {bam}")
    df = pd.concat(parts, ignore_index=True)
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), out)
    print(bam, out, len(df), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
