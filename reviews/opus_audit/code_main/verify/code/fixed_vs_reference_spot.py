# research/reviews/opus_audit/code_main/verify/code/fixed_vs_reference_spot.py
"""CM-F1 spot check: is the auditor's rebuilt all-pair file the same (ch,left,span) multiset as an independent
all-pair route, and are MAPQ>=30 counts equal? Two libraries."""
from datetime import datetime, timezone
import numpy as np, pyarrow.parquet as pq
FIX = "/data2/codex/work/scratch/opus_audit/code_main/fragments_fixed/"
PAIRS = [("H2AK119ubEarlyMut4.parquet", "/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarlyMut4.parquet"),
         ("RING1B_260810_2_mut.parquet", "/data2/codex/work/retained/polycomb/bam_fragments/Ring1Bmut1.parquet")]
def key(p):
    t = pq.read_table(p, columns=["ch", "left", "span", "mapq"]).to_pandas()
    k = (t.ch.to_numpy(np.uint64) << 48) | (t.left.to_numpy(np.uint64) << 16) | t.span.to_numpy(np.uint64)
    return np.sort(k), int((t.mapq >= 30).sum())
print("start", datetime.now(timezone.utc).isoformat())
for a, b in PAIRS:
    ka, qa = key(FIX + a); kb, qb = key(b)
    print(a, "rows", len(ka), len(kb), "multiset_equal", len(ka) == len(kb) and bool(np.array_equal(ka, kb)), "q30", qa, qb)
print("end", datetime.now(timezone.utc).isoformat())
