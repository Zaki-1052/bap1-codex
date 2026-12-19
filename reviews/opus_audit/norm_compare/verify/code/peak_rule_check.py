# research/reviews/opus_audit/norm_compare/verify/code/peak_rule_check.py
"""Why does my H3K27ac TMM-on-peaks offset (+0.011) differ from the unit's (+0.040)?
Compare column sums of my peak counts (readable midpoints only) and the unit's matrix, then recount H3K27ac
peaks WITHOUT the readable filter (all kept midpoints, peak = [start, end)) and export for a TMM rerun."""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

S = Path("/data2/codex/work/scratch/opus_audit")
out = []
for m in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
    a = pd.read_csv(S / f"norm_compare/matrices/adult_{m}_peaks.tsv.gz", sep="\t")
    b = pd.read_csv(S / f"norm_compare_verify/r_in/{m}_peaks.tsv.gz", sep="\t")[a.columns]
    for c in a.columns:
        out.append(dict(mark=m, name=c, unit_sum=int(a[c].sum()), verify_readable_sum=int(b[c].sum())))
libs = pd.read_csv(S / "norm_compare_verify/libs.tsv", sep="\t", dtype=str)
pk = pd.read_csv(S / "norm_compare_verify/counts/peaks_H3K27ac.tsv", sep="\t")
sub = libs[(libs.system == "adult") & (libs.mark == "H3K27ac")]
M = {}
for r in sub.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)].drop_duplicates(["ch", "left", "span"])
    mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    ch = t.ch.to_numpy(np.int64)
    cnt = np.zeros(len(pk), dtype=np.int64)
    for ci in range(1, 20):
        d = pk[pk.c == f"chr{ci}"]
        s, e = d.s.to_numpy(np.int64), d.e.to_numpy(np.int64)
        mm = mid[ch == ci]
        j = np.searchsorted(s, mm, side="right") - 1
        ok = j >= 0
        ok[ok] = mm[ok] < e[j[ok]]
        cnt[d.index.to_numpy()] += np.bincount(j[ok], minlength=len(d))[:len(d)]
    M[r.name] = cnt
A = pd.DataFrame(M)
A.to_csv(S / "norm_compare_verify/r_in/H3K27ac_peaks_allmid.tsv.gz", sep="\t", index=False)
o = pd.DataFrame(out)
o["verify_allmid_sum"] = o.name.map({k: int(v.sum()) for k, v in M.items()})
o.to_csv("/data2/codex/research/reviews/opus_audit/norm_compare/verify/results/peak_count_rule_check.tsv", sep="\t", index=False)
print(o.to_string())
