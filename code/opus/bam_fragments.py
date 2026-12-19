# research/code/opus/bam_fragments.py
"""Convert a properly paired CUT&RUN BAM to a fragment parquet with the same columns
as the retained public-read fragment files (work/retained/fragments/*.parquet).

Fragment = leftmost mate POS-1 (0-based) and |TLEN|, from read-1 records of proper pairs
(samtools -f 0x42) with TLEN > 0 to count each pair once. Autosomes chr1-19 only.
MAPQ is the read-1 MAPQ (the retained public files use the pair minimum; record this difference).
Usage: python bam_fragments.py BAM OUT.parquet
"""
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
CHROMS = {f"chr{i}": i for i in range(1, 20)}


def main(bam, out):
    cmd = [SAMTOOLS, "view", "-f", "66", bam] + list(CHROMS)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    awk = subprocess.Popen(["awk", "-F", "\t", "-v", "OFS=\t", "$9>0{print $3,$4-1,$9,$5}"],
                           stdin=proc.stdout, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    chunks = []
    for chunk in pd.read_csv(awk.stdout, sep="\t", header=None, names=["chrom", "left", "span", "mapq"],
                             chunksize=5_000_000, dtype={"chrom": str, "left": np.int64, "span": np.int64, "mapq": np.int64}):
        chunk = chunk[chunk.chrom.isin(CHROMS) & (chunk.span < 65535)]
        chunks.append(pd.DataFrame({
            "ch": chunk.chrom.map(CHROMS).astype(np.uint8),
            "left": chunk.left.astype(np.uint32),
            "span": chunk.span.astype(np.uint16),
            "mapq": chunk.mapq.astype(np.uint8),
        }))
    if proc.wait() != 0 or awk.wait() != 0:
        raise SystemExit(f"samtools/awk failed for {bam}")
    df = pd.concat(chunks, ignore_index=True)
    if df.empty:
        raise SystemExit(f"no fragments from {bam}")
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), out)
    print(bam, len(df), file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
