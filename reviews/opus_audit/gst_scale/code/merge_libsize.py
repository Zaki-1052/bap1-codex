# research/reviews/opus_audit/gst_scale/code/merge_libsize.py
"""Merge DiffBind library sizes (MAPQ>=15 records / 2, from libsize_q15.sh logs) into results/lib_table.tsv.
Run after lib_table.py and libsize_q15.sh. Idempotent: if the columns exist, checks they agree.
(The original merge at 19:21 UTC was an inline snippet with the same logic; this script reproduces it.)"""
import glob
from pathlib import Path
import pandas as pd
D = Path(__file__).resolve().parents[1]
rows = []
for f in sorted(glob.glob(str(D / "logs/libsize_q15_w*.log"))):
    for l in open(f):
        if l.startswith("/data2"):
            b, n = l.rstrip().split("\t"); rows.append((b, int(n)))
L = pd.DataFrame(rows, columns=["bam", "records_q15"]); L["diffbind_libsize"] = L.records_q15 / 2
d = pd.read_csv(D / "results/lib_table.tsv", sep="\t")
if "diffbind_libsize" in d.columns:
    m = d.merge(L, on="bam", suffixes=("", "_new"), validate="1:1")
    assert len(m) == 30 and (m.records_q15 == m.records_q15_new).all() and (m.diffbind_libsize == m.diffbind_libsize_new).all()
    print("lib_table already merged; values agree for", len(m), "libraries")
else:
    d = d.merge(L, on="bam", validate="1:1"); assert len(d) == 30
    d.to_csv(D / "results/lib_table.tsv", sep="\t", index=False); print("merged", len(d))
