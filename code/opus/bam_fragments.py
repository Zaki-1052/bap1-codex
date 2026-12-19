# research/code/opus/bam_fragments.py
"""Convert a properly paired CUT&RUN BAM to a fragment parquet with the same columns
as the retained public-read fragment files (work/retained/fragments/*.parquet).

FIX, December 19, 2026 (Opus closing audit, register rows A2/U1/M1; tested replacement
reviews/opus_audit/code_main/code/bam_fragments_fixed.py). The first version selected
proper-pair read-1 records (samtools -f 66), which already gives one record per pair, and then
kept only TLEN > 0. That second filter discarded every pair whose read 1 is the right-hand mate,
i.e. a random half of all fragments (49.7-50.3% kept in all 32 libraries). The earlier half-pair
outputs are kept in work/retained/opus/fragments_halfpair_superseded/; the original code is in
research Git history (commit 7e47aaf and earlier).

Fragment = one record per proper pair (read 1, -f 66; secondary/supplementary excluded with
-F 2304), mates on the same chromosome (RNEXT "="), left = min(POS, PNEXT) - 1 (0-based),
span = |TLEN| (outer span), 0 < span < 65535. Autosomes chr1-19 only.
MAPQ is the read-1 MAPQ (the retained public files use the pair minimum; in all 32 lab libraries the
read-1 MAPQ>=30 count equals the pair-minimum MAPQ>=30 count of an independent all-pair route).
Columns: ch (uint8), left (uint32), span (uint16), mapq (uint8), tlen_pos (uint8; 1 if read 1 is
the leftmost mate, i.e. the pairs the first version kept).
Usage: python bam_fragments.py BAM OUT.parquet
"""
import subprocess
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
CHROMS = {f"chr{i}": i for i in range(1, 20)}


def main(bam, out):
    cmd = [SAMTOOLS, "view", "-@", "2", "-f", "66", "-F", "2304", bam] + list(CHROMS)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    # $7 == "=" for same-chromosome mates; left = min(POS, PNEXT) - 1; span = |TLEN|
    awk = subprocess.Popen(["awk", "-F", "\t", "-v", "OFS=\t",
                            '$7=="=" && $9!=0 {l=($4<$8?$4:$8); s=($9<0?-$9:$9); print $3,l-1,s,$5,($9>0)}'],
                           stdin=proc.stdout, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    chunks = []
    for chunk in pd.read_csv(awk.stdout, sep="\t", header=None, names=["chrom", "left", "span", "mapq", "tlen_pos"],
                             chunksize=5_000_000, dtype={"chrom": str, "left": np.int64, "span": np.int64, "mapq": np.int64,
                                                         "tlen_pos": np.int64}):
        chunk = chunk[chunk.chrom.isin(CHROMS) & (chunk.span > 0) & (chunk.span < 65535) & (chunk.left >= 0)]
        chunks.append(pd.DataFrame({
            "ch": chunk.chrom.map(CHROMS).astype(np.uint8),
            "left": chunk.left.astype(np.uint32),
            "span": chunk.span.astype(np.uint16),
            "mapq": chunk.mapq.astype(np.uint8),
            "tlen_pos": chunk.tlen_pos.astype(np.uint8),
        }))
    if proc.wait() != 0 or awk.wait() != 0:
        raise SystemExit(f"samtools/awk failed for {bam}")
    df = pd.concat(chunks, ignore_index=True)
    if df.empty:
        raise SystemExit(f"no fragments from {bam}")
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), out)
    print(datetime.now(timezone.utc).isoformat(), bam, "rows", len(df), "tlen_pos", int(df.tlen_pos.sum()),
          file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
