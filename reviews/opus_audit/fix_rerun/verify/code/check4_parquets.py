# research/reviews/opus_audit/fix_rerun/verify/code/check4_parquets.py
"""Check 4 (work/retained part): the 32 superseded half-pair parquets are the originals.

For each library: md5 of the superseded and live parquets against the md5 lists written by the rerun;
row count of the superseded file (parquet metadata) against the count printed by the ORIGINAL half-pair
build (temporal_order/logs/superseded/bam_fragments.log.halfpair, written 10:17-10:56 UTC, before the
rerun) and against n_opus in upstream/results/fragment_parity_libraries.tsv (recorded earlier by another
audit unit); file mtimes.
Usage: python check4_parquets.py OUT.tsv
"""
import hashlib
import os
import sys
from datetime import datetime, timezone

import pandas as pd
import pyarrow.parquet as pq

R = "/data2/codex/research/"
FR = R + "reviews/opus_audit/fix_rerun/"
NEW = "/data2/codex/work/retained/opus/fragments/"
OLD = "/data2/codex/work/retained/opus/fragments_halfpair_superseded/"


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def md5list(p):
    d = {}
    for line in open(p):
        h, f = line.split()
        d[os.path.basename(f)] = h
    return d


jobs = pd.read_csv(FR + "results/jobs_all.txt", sep=" ", header=None, names=["bam", "name"])
logged = {}
for line in open(R + "investigations/temporal_order/logs/superseded/bam_fragments.log.halfpair"):
    parts = line.split()
    if len(parts) == 2 and parts[0].endswith(".bam"):
        logged[parts[0]] = int(parts[1])
par = pd.read_csv(R + "reviews/opus_audit/upstream/results/fragment_parity_libraries.tsv", sep="\t")
par = dict(zip(par.name, par.n_opus))
mn, mo = md5list(FR + "results/md5_fullpair_fragments.txt"), md5list(FR + "results/md5_halfpair_superseded_fragments.txt")
rows = []
for r in jobs.itertuples():
    o, n = OLD + r.name, NEW + r.name
    stem = r.name.removesuffix(".parquet")
    rec = {"library": stem, "old_rows": pq.ParquetFile(o).metadata.num_rows, "new_rows": pq.ParquetFile(n).metadata.num_rows,
           "logged_halfpair_rows": logged.get(r.bam), "upstream_n_opus": par.get(stem),
           "old_mtime": datetime.fromtimestamp(os.path.getmtime(o), timezone.utc).strftime("%H:%M:%S"),
           "new_mtime": datetime.fromtimestamp(os.path.getmtime(n), timezone.utc).strftime("%H:%M:%S"),
           "old_md5_ok": md5(o) == mo.get(r.name), "new_md5_ok": md5(n) == mn.get(r.name)}
    rec["old_rows_eq_logged"] = rec["old_rows"] == rec["logged_halfpair_rows"]
    rec["old_rows_eq_upstream"] = (rec["upstream_n_opus"] is None) or rec["old_rows"] == rec["upstream_n_opus"]
    rec["new_over_old"] = rec["new_rows"] / rec["old_rows"]
    rows.append(rec)
D = pd.DataFrame(rows)
D.to_csv(sys.argv[1], sep="\t", index=False)
print(D.to_string(index=False))
print("all old md5 ok", D.old_md5_ok.all(), "| all new md5 ok", D.new_md5_ok.all(),
      "| old rows == original build log", D.old_rows_eq_logged.all(),
      "| old rows == upstream n_opus (where recorded)", D.old_rows_eq_upstream.all(),
      f"| upstream recorded for {D.upstream_n_opus.notna().sum()} libs",
      f"| new/old range {D.new_over_old.min():.4f}-{D.new_over_old.max():.4f}")
