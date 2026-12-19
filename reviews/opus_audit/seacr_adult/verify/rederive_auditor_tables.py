# research/reviews/opus_audit/seacr_adult/verify/rederive_auditor_tables.py
"""Re-derive the auditor's reported ranges from the auditor's own saved per-peak table (peak_level.tsv.gz), not from
class_summary.tsv, and compare. Read only.
Run: /data2/codex/work/environments/astra/bin/python -I rederive_auditor_tables.py > logs/rederive_auditor_tables.log 2>&1"""
import datetime as dt

import numpy as np
import pandas as pd

A = "/data2/codex/research/reviews/opus_audit/seacr_adult/results"
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
cs = pd.read_csv(f"{A}/class_summary.tsv", sep="\t")
p = pd.read_csv(f"{A}/peak_level.tsv.gz", sep="\t")
rows = []
for r in cs.itertuples(index=False):
    g = p[(p["mark"] == r.mark) & (p.sid == r.sid) & (p.run == r.assigned_run)]
    out = dict(mark=r.mark, sid=r.sid, n=len(g))
    for v in ("all_dup", "all_dedup", "lt120_dup", "lt120_dedup", "all_dup_q30"):
        x = g[f"{v}_reg"].to_numpy()
        c5 = g.maxsig.to_numpy()
        ok = x > 0
        out[f"{v}_exact"] = int((x == c5).sum())
        out[f"{v}_within10"] = int((np.abs(x - c5) <= 0.1 * c5).sum())
        out[f"{v}_median"] = float(np.median(c5[ok] / x[ok]))
    d = g.all_dup_reg - g.maxsig
    out["mean_rel_diff"] = float((d / g.maxsig).mean())
    rows.append(out)
t = pd.DataFrame(rows)
t.to_csv("results/rederived_auditor_ranges.tsv", sep="\t", index=False)
for v in ("all_dup", "all_dedup", "lt120_dup", "lt120_dedup", "all_dup_q30"):
    print(f"{v}: exact {t[f'{v}_exact'].min()}-{t[f'{v}_exact'].max()}; within10 {t[f'{v}_within10'].min()}-"
          f"{t[f'{v}_within10'].max()}; median {t[f'{v}_median'].min():.3f}-{t[f'{v}_median'].max():.3f}")
chk = (t.all_dup_exact.values == cs.all_dup_exact.values).all() and (t.all_dedup_exact.values == cs.all_dedup_exact.values).all()
print("per-file exact counts identical to class_summary.tsv:", bool(chk))
q = t.all_dup_q30_exact < t.all_dup_exact
is0401 = cs.lab_date.values == "2025-04-01"
print(f"MAPQ>=30 fewer exact than unfiltered: {int(q[~is0401].sum())}/{int((~is0401).sum())} files outside 2025-04-01; "
      f"{int(q[is0401].sum())}/{int(is0401.sum())} in 2025-04-01")
print("2025-04-01 mean rel diff:", t[is0401].mean_rel_diff.round(4).tolist())
print("other dates mean rel diff range:", round(t[~is0401].mean_rel_diff.min(), 4), round(t[~is0401].mean_rel_diff.max(), 4))
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)
