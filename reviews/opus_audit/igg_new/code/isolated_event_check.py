# research/reviews/opus_audit/igg_new/code/isolated_event_check.py
"""Among single-run isolated events (results/isolated_events.tsv.gz from characterize.py), how many have value 2
over exactly three 50 bp bins (two counted units on one ~100-150 bp span)?"""
import datetime
from pathlib import Path
import pandas as pd
R = Path(__file__).resolve().parents[1] / "results"
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
E = pd.read_csv(R / "isolated_events.tsv.gz", sep="\t")
for t, d in E.groupby("track"):
    one = d[d.n_runs == 1]; six = one[one.binhits == 6]
    print(t, "single-run", len(one), "six-hit", len(six), "of which extent150&maxv2", round(((six.extent == 150) & (six.maxv == 2)).mean(), 3),
          "share of single-run with extent150&maxv2", round(((one.extent == 150) & (one.maxv == 2)).mean(), 3))
