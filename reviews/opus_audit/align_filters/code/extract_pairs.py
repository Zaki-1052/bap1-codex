# research/reviews/opus_audit/align_filters/code/extract_pairs.py
"""Convert a lab CUT&RUN BAM (coordinate-sorted, proper pairs only after the lab's `-f 3`)
into a fragment parquet that keeps BOTH mates' MAPQ, so MAPQ filters can be applied the way
DiffBind applies them (per read: a pair survives only if both mates pass) and the way a
pair-minimum rule would.

One pass, no name sorting: gawk pairs mates by read name in a dictionary that is emptied as
each mate is found (proper-pair mates lie within ~500 bp in a coordinate-sorted file).

Columns: ch (1-19 autosomes, 20 chrX, 21 chrY, 22 chrM, 23 any other contig), left (0-based
leftmost mate start), span (|TLEN|), mq1 (read-1 MAPQ), mq2 (read-2 MAPQ), dupflag (0x400 set on
either mate; expected 0 in the lab's pre-MarkDuplicates `sorted/` BAMs), r1fwd (read 1 on +).
All chromosomes are kept because DiffBind's library size counts every record.
Usage: python extract_pairs.py BAM OUT.parquet
"""
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
CODE = {f"chr{i}": i for i in range(1, 20)}
CODE.update({"chrX": 20, "chrY": 21, "chrM": 22})

AWK = r'''
BEGIN { FS = "\t"; OFS = "\t" }
$7 != "=" { nother++; next }
{
  k = $1
  if (k in m) {
    split(m[k], a, " ")
    f1 = a[1]; p1 = a[2]; q1 = a[3]
    f2 = $2; p2 = $4; q2 = $5
    left = (p1 < p2 ? p1 : p2) - 1
    t = $9; if (t < 0) t = -t
    if (and(f1, 64)) { mq1 = q1; mq2 = q2; fr = f1 } else { mq1 = q2; mq2 = q1; fr = f2 }
    dup = (and(f1, 1024) || and(f2, 1024)) ? 1 : 0
    fwd = and(fr, 16) ? 0 : 1
    print $3, left, t, mq1, mq2, dup, fwd
    delete m[k]
  } else {
    m[k] = $2 " " $4 " " $5
  }
}
END { n = 0; for (k in m) n++; print "UNPAIRED", n, nother > "/dev/stderr" }
'''


def main(bam, out):
    t0 = time.time()
    view = subprocess.Popen([SAMTOOLS, "view", "-@", "1", "-f", "2", "-F", "2308", bam],
                            stdout=subprocess.PIPE, bufsize=1 << 20)
    awk = subprocess.Popen(["gawk", AWK], stdin=view.stdout, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
    view.stdout.close()
    chunks = []
    names = ["chrom", "left", "span", "mq1", "mq2", "dupflag", "r1fwd"]
    for c in pd.read_csv(awk.stdout, sep="\t", header=None, names=names, chunksize=4_000_000,
                         dtype={"chrom": str, "left": np.int64, "span": np.int64, "mq1": np.int64,
                                "mq2": np.int64, "dupflag": np.int64, "r1fwd": np.int64}):
        if (c.span >= 65535).any():
            raise SystemExit(f"span >= 65535 in {bam}")
        ch = c.chrom.map(CODE).fillna(23).astype(np.uint8)
        chunks.append(pd.DataFrame({"ch": ch, "left": c.left.astype(np.uint32),
                                    "span": c.span.astype(np.uint16), "mq1": c.mq1.astype(np.uint8),
                                    "mq2": c.mq2.astype(np.uint8), "dupflag": c.dupflag.astype(np.uint8),
                                    "r1fwd": c.r1fwd.astype(np.uint8)}))
    err = awk.stderr.read()
    if view.wait() != 0 or awk.wait() != 0:
        raise SystemExit(f"samtools/gawk failed for {bam}: {err}")
    df = pd.concat(chunks, ignore_index=True)
    if df.empty:
        raise SystemExit(f"no pairs from {bam}")
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), out)
    print(f"{bam}\tpairs={len(df)}\t{err.strip()}\tsec={time.time() - t0:.0f}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
