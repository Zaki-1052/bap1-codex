# research/reviews/opus_audit/code_main/code/check_half_pairs.py
"""Reproduction of the suspected defect in research/code/opus/bam_fragments.py.

bam_fragments.py reads read-1 records of proper pairs (samtools -f 66) and keeps only TLEN > 0.
Because -f 66 already yields one record per pair, the TLEN > 0 filter drops every pair whose
read 1 is the right-hand mate (about half of all pairs).

Check: Astra's work/retained/fragments/original/H3K27acEarly*.parquet were built from the same
lab BAMs with pairs.cpp (all proper autosomal pairs, outer endpoints, pair-minimum MAPQ, fwd_r1 flag).
If the defect is real, the Opus parquet should equal the fwd_r1 == 1 subset of Astra's file
(same left and span; MAPQ may differ because Opus keeps read-1 MAPQ rather than the pair minimum).
Usage: python check_half_pairs.py OUT.tsv
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ASTRA = "/data2/codex/work/retained/fragments/original/{n}.parquet"
OPUS = "/data2/codex/work/retained/opus/fragments/{n}.parquet"
NAMES = [f"H3K27acEarly{g}{i}" for g in ["Ctrl", "Mut"] for i in range(1, 5)]


def key(df):
    return (df.ch.to_numpy(np.uint64) << np.uint64(48)) | (df.left.to_numpy(np.uint64) << np.uint64(16)) | df.span.to_numpy(np.uint64)


rows = []
for n in NAMES:
    a = pq.read_table(ASTRA.format(n=n), columns=["ch", "left", "span", "mapq", "fwd_r1"]).to_pandas()
    o = pq.read_table(OPUS.format(n=n), columns=["ch", "left", "span", "mapq"]).to_pandas()
    a1 = a[a.fwd_r1 == 1]
    ka, ka1, ko = np.sort(key(a)), np.sort(key(a1)), np.sort(key(o))
    same_as_fwd = bool(ka1.size == ko.size and np.array_equal(ka1, ko))
    rows.append({"library": n, "astra_all_pairs": len(a), "astra_fwd_r1": len(a1), "opus_rows": len(o),
                 "opus_over_astra": len(o) / len(a), "opus_equals_astra_fwd_r1_multiset": same_as_fwd,
                 "opus_q30": int((o.mapq >= 30).sum()), "astra_fwd_r1_q30_pairmin": int((a1.mapq >= 30).sum())})
    print(datetime.now(timezone.utc).isoformat(), rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
