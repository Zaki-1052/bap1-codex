# research/reviews/opus_audit/fix_rerun/verify/code/check1b_polycomb_keys.py
"""Check 1b: new opus RING1B parquets vs the independently built polycomb parquets (other_assays input).

work/retained/polycomb/bam_fragments/Ring1B*.parquet were made by a different route (investigations/polycomb),
with pair-minimum MAPQ. Compare per library: all rows, MAPQ>=30 rows, and the set of unique MAPQ>=30
(ch, left, span) keys (the unit every downstream count uses).
Usage: python check1b_polycomb_keys.py OUT.tsv
"""
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

NEW = "/data2/codex/work/retained/opus/fragments/"
PC = "/data2/codex/work/retained/polycomb/bam_fragments/"
MAP = {"Ring1Bctrl1": "RING1B_260810_1_ctrl", "Ring1Bmut1": "RING1B_260810_2_mut", "Ring1Bctrl2": "RING1B_260810_3_ctrl",
       "Ring1Bmut2": "RING1B_260810_4_mut", "Ring1Bctrl3": "RING1B_260810_5_ctrl", "Ring1Bmut3": "RING1B_260810_6_mut",
       "Ring1Bctrl4": "RING1B_260430_9_ctrl", "Ring1Bmut4": "RING1B_260430_10_mut"}


def keys(path):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    q = t[t.mapq >= 30]
    k = (q.ch.to_numpy(np.uint64) << np.uint64(48)) | (q.left.to_numpy(np.uint64) << np.uint64(16)) | q.span.to_numpy(np.uint64)
    return len(t), len(q), np.unique(k)


rows = []
for pcn, on in MAP.items():
    a_n, a_q, a_k = keys(PC + pcn + ".parquet")
    b_n, b_q, b_k = keys(NEW + on + ".parquet")
    rows.append({"polycomb": pcn, "opus": on, "rows_polycomb": a_n, "rows_opus": b_n, "q30_polycomb_pairmin": a_q,
                 "q30_opus_read1": b_q, "uniq_q30_polycomb": len(a_k), "uniq_q30_opus": len(b_k),
                 "uniq_keys_identical": bool(len(a_k) == len(b_k) and (a_k == b_k).all())})
    print(rows[-1], flush=True)
D = pd.DataFrame(rows)
D.to_csv(sys.argv[1], sep="\t", index=False)
print("all identical:", bool(D.uniq_keys_identical.all()), "rows equal:", bool((D.rows_polycomb == D.rows_opus).all()),
      "q30 equal:", bool((D.q30_polycomb_pairmin == D.q30_opus_read1).all()))
