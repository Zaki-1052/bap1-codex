# research/reviews/opus_audit/fix_rerun/code/validate_fragments.py
"""Validate the regenerated full-pair fragment parquets against the half-pair originals and the auditor's copies.

For each of the 32 libraries in JOBS:
  - rows and MAPQ>=30 rows, old (half-pair) vs new (fixed bam_fragments.py); ratio expected 0.497-0.503;
  - old rows == new rows with tlen_pos == 1, as a sorted multiset of (ch, left, span, mapq)
    (the first version kept exactly the read-1-leftmost pairs);
  - every old (ch, left, span) key present among the new keys;
  - new file identical to the auditor's rebuild in work/scratch/opus_audit/code_main/fragments_fixed/
    (md5 and, if md5 differs, column-wise content after sorting);
  - md5 of old and new files.
Usage: python validate_fragments.py JOBS OLD_DIR NEW_DIR AUDITOR_DIR OUT.tsv
Fails (exit 1) if any library violates the ratio window, the multiset identity or the auditor equality.
"""
import hashlib
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

JOBS, OLD, NEW, AUD, OUT = sys.argv[1:6]
COLS = ["ch", "left", "span", "mapq"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def sorted_frame(df, cols):
    return df[cols].sort_values(cols, kind="mergesort").reset_index(drop=True)


rows = []
fail = []
for line in open(JOBS):
    bam, name = line.split()
    o = pq.read_table(f"{OLD}/{name}").to_pandas()
    n = pq.read_table(f"{NEW}/{name}").to_pandas()
    rec = {"library": name, "bam": bam, "rows_old": len(o), "rows_new": len(n),
           "ratio_rows": len(o) / len(n),
           "q30_old": int((o.mapq >= 30).sum()), "q30_new": int((n.mapq >= 30).sum())}
    rec["ratio_q30"] = rec["q30_old"] / rec["q30_new"]
    rec["tlen_pos_new"] = int(n.tlen_pos.sum())
    # identity of the kept half
    a = sorted_frame(o, COLS)
    b = sorted_frame(n[n.tlen_pos == 1], COLS)
    rec["old_equals_new_tlenpos"] = bool(len(a) == len(b) and (a.to_numpy() == b.to_numpy()).all())
    # key containment (ch, left, span)
    ko = pd.MultiIndex.from_frame(o[["ch", "left", "span"]].drop_duplicates())
    kn = pd.MultiIndex.from_frame(n[["ch", "left", "span"]].drop_duplicates())
    rec["old_keys_in_new_frac"] = float(ko.isin(kn).mean())
    # auditor copy
    aud = f"{AUD}/{name}"
    rec["md5_old"] = md5(f"{OLD}/{name}")
    rec["md5_new"] = md5(f"{NEW}/{name}")
    rec["md5_auditor"] = md5(aud)
    if rec["md5_new"] == rec["md5_auditor"]:
        rec["equals_auditor"] = True
    else:
        x = pq.read_table(aud).to_pandas()
        cols = list(n.columns)
        rec["equals_auditor"] = bool(list(x.columns) == cols and len(x) == len(n) and
                                     (sorted_frame(x, cols).to_numpy() == sorted_frame(n, cols).to_numpy()).all())
    ok = (0.497 <= rec["ratio_rows"] <= 0.503) and rec["old_equals_new_tlenpos"] and rec["equals_auditor"] \
        and rec["old_keys_in_new_frac"] == 1.0
    rec["pass"] = ok
    if not ok:
        fail.append(name)
    rows.append(rec)
    print(datetime.now(timezone.utc).isoformat(), name, {k: rec[k] for k in
          ["rows_old", "rows_new", "ratio_rows", "ratio_q30", "old_equals_new_tlenpos", "old_keys_in_new_frac", "equals_auditor"]},
          flush=True)
D = pd.DataFrame(rows)
D.to_csv(OUT, sep="\t", index=False, float_format="%.6f")
print("ratio_rows range", D.ratio_rows.min(), D.ratio_rows.max(), "ratio_q30 range", D.ratio_q30.min(), D.ratio_q30.max())
print("libraries", len(D), "pass", int(D["pass"].sum()), "fail", fail)
if fail:
    sys.exit(1)
