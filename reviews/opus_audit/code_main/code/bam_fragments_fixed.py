# research/reviews/opus_audit/code_main/code/bam_fragments_fixed.py
"""Corrected copy of research/code/opus/bam_fragments.py (audit replacement; the original is unchanged).

Defect in the original: samtools -f 66 (proper pair + read 1) already returns one record per pair,
and the extra awk filter TLEN > 0 then discards every pair whose read 1 is the right-hand mate,
i.e. about half of all pairs (reproduced in check_half_pairs.py).

Fix: keep every read-1 record of a proper pair. Fragment left = min(POS, PNEXT) - 1 (0-based),
span = |TLEN| (outer span, as in the original for TLEN > 0). MAPQ stays the read-1 MAPQ so that the
only change relative to the original is the dropped half. Autosomes chr1-19 only; 0 < span < 65535.
Usage: python bam_fragments_fixed.py BAM OUT.parquet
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
    print(datetime.now(timezone.utc).isoformat(), bam, "rows", len(df), "tlen_pos", int(df.tlen_pos.sum()), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
