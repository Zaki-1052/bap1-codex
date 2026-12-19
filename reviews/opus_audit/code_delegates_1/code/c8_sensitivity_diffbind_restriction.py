# research/reviews/opus_audit/code_delegates_1/code/c8_sensitivity_diffbind_restriction.py
"""Audit check C8 (sensitivity/README item 3 table): 'quiet intergenic DNA outside any DiffBind ub peak'
by distance to control H3K27ac. The DiffBind consensus (up/down/invariant) was built from all 12 libraries,
so excluding it conditions on the outcome (mutant gains in quiet DNA are removed). Compares the per-stratum
date-paired log2 mut/ctrl share of quiet_inter with and without the ovl==0 restriction, using the delegate's
own per-library counts and functions. Also reports the territory removed."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/sensitivity/code")
from summarize_variants import load, decode_main, effects, DIST_NAMES, NDIST  # noqa: E402
CNT = "/data2/codex/research/investigations/ub_composition/sensitivity/results/counts"
cnt, rec, terr, meta = load(CNT)
m = decode_main(cnt[(cnt.mapping == "lab") & (cnt.variant == "q30_dedup") & (cnt.scheme == "main")])
tm = decode_main(terr[terr.scheme == "main"].rename(columns={"bins": "count"}))
tot = m[m.lab != 7].groupby("srr")["count"].sum()
rows = []
for lab, lname in [(0, "quiet_inter"), (1, "quiet_genic")]:
    for restr, sel in [("all_ovl", lambda d: d.lab == lab), ("ovl0_only", lambda d: (d.lab == lab) & (d.ovl == 0)),
                       ("ovl_nonzero_only", lambda d: (d.lab == lab) & (d.ovl > 0)),
                       ("ovl_up_only", lambda d: (d.lab == lab) & (d.ovl == 1))]:
        c = m[sel(m)].groupby(["srr", "dac"])["count"].sum().unstack("dac", fill_value=0).reindex(columns=range(NDIST), fill_value=0)
        c.columns = DIST_NAMES
        e = effects(c.div(tot, axis=0).replace(0, np.nan), meta)
        bp = tm[sel(tm)].groupby("dac")["count"].sum().reindex(range(NDIST), fill_value=0) * 50
        for dn, b in zip(DIST_NAMES, bp):
            v = e[dn]
            rows.append(dict(cls=lname, restriction=restr, distance=dn, territory_mb=b / 1e6, mean_over_dates=v.mean(),
                             n_dates_negative=int((v < 0).sum()), per_date=";".join(f"{x:+.3f}" for x in v)))
r = pd.DataFrame(rows)
r.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c8_quiet_by_distance_diffbind_restriction.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
q = r[r.distance.isin(DIST_NAMES[5:])]
print(q.pivot_table(index=["cls", "distance"], columns="restriction", values="mean_over_dates", sort=False).round(3).to_string())
print(q.pivot_table(index=["cls", "distance"], columns="restriction", values="territory_mb", sort=False).round(2).to_string())
