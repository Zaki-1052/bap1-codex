# research/reviews/opus_audit/rederive_me3_compartment/verify/f1_dup_rates.py
"""F1 follow-up: duplicate fraction among MAPQ>=30 rows in the half-pair files used by O2/O3.

A half-pair subset keeps a fragment with k identical copies with probability 1 - 2^-k, so after
deduplication it over-represents duplicated fragments when duplication is high. Report, per file,
rows with MAPQ>=30, unique (ch,left,span) among them, and the duplicate fraction.
Usage: python f1_dup_rates.py
"""
import glob
from datetime import datetime, timezone

import numpy as np
import pyarrow.parquet as pq

print("start", datetime.now(timezone.utc).isoformat())
files = sorted(glob.glob("/data2/codex/work/retained/opus/fragments/*.parquet")) + \
    sorted(glob.glob("/data2/codex/work/retained/polycomb/bam_fragments/*.parquet"))
for f in files:
    t = pq.read_table(f, columns=["ch", "left", "span", "mapq"])
    keep = t.column("mapq").to_numpy() >= 30
    ch = t.column("ch").to_numpy()[keep].astype(np.uint64)
    left = t.column("left").to_numpy()[keep].astype(np.uint64)
    span = t.column("span").to_numpy()[keep].astype(np.uint64)
    n = ch.size
    u = np.unique((ch << np.uint64(48)) | (left << np.uint64(16)) | span).size
    print(f"{f.split('/')[-2]}/{f.split('/')[-1]}\tmapq30_rows={n}\tunique={u}\tdup_fraction={1 - u / n:.4f}", flush=True)
print("end", datetime.now(timezone.utc).isoformat())
