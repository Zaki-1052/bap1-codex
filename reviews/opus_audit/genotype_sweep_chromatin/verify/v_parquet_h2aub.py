# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_parquet_h2aub.py
"""Verifier recount of adult H2AK119ub (and H3K27ac) public fragment parquets at Bap1.
MAPQ>=30, midpoint = left + span//2, core/flankA/flankB as in v_count.py; counts raw,
collapsed on (left, span) ['ns'], and on (left, span, fwd_r1) ['st'].
Usage: python v_parquet_h2aub.py OUT.tsv name=path ..."""
import sys
import numpy as np
import pyarrow.parquet as pq
W = {"core": (31254032, 31256791), "Ld": (31243400, 31249000), "pr": (31249000, 31253400), "R": (31257400, 31267400)}
rows = []
for arg in sys.argv[2:]:
    name, p = arg.split("=", 1)
    t = pq.read_table(p, columns=["ch", "left", "span", "mapq", "fwd_r1"], filters=[("ch", "=", 14)])
    left = t.column("left").to_numpy().astype(np.int64); span = t.column("span").to_numpy().astype(np.int64)
    fwd = t.column("fwd_r1").to_numpy(); mq = t.column("mapq").to_numpy()
    k = mq >= 30
    left, span, fwd = left[k], span[k], fwd[k]
    mid = left + span // 2
    r = {"library": name}
    for w, (a, b) in W.items():
        m = (mid >= a) & (mid < b)
        r[f"raw_{w}"] = int(m.sum())
        r[f"ns_{w}"] = len(set(zip(left[m].tolist(), span[m].tolist())))
        r[f"st_{w}"] = len(set(zip(left[m].tolist(), span[m].tolist(), fwd[m].tolist())))
    rows.append(r); print(r, flush=True)
keys = list(rows[0])
with open(sys.argv[1], "w") as f:
    f.write("\t".join(keys) + "\n")
    for r in rows:
        f.write("\t".join(str(r[x]) for x in keys) + "\n")
