# research/reviews/opus_audit/seacr_adult/mismatch_direction.py
"""Direction of column-5 mismatches for the assigned library of each peak file (all_dup and MAPQ>=30, column-6 region).
Run: /data2/codex/work/environments/astra/bin/python -I mismatch_direction.py > logs/mismatch_direction.log 2>&1"""
import datetime as dt
import pandas as pd
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
s = pd.read_csv("results/class_summary.tsv", sep="\t")
p = pd.read_csv("results/peak_level.tsv.gz", sep="\t")
rows = []
for r in s.itertuples(index=False):
    g = p[(p["mark"] == r.mark) & (p.sid == r.sid) & (p.run == r.assigned_run)]
    assert len(g) == r.n
    for v in ("all_dup_reg", "all_dup_q30_reg", "all_dedup_reg"):
        d = g[v] - g.maxsig
        rows.append(dict(mark=r.mark, sid=r.sid, date=r.lab_date, public=r.assigned_public, variant=v, n=len(g),
                         equal=int((d == 0).sum()), pileup_higher=int((d > 0).sum()), pileup_lower=int((d < 0).sum()),
                         median_rel_diff=float((d / g.maxsig).median()), mean_rel_diff=float((d / g.maxsig).mean()),
                         open_end=int(g.open_end.sum())))
out = pd.DataFrame(rows)
out.to_csv("results/mismatch_direction.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(out.to_string(index=False))
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)
