# research/reviews/opus_audit/offset_marks/code/proxy_totals.py
"""Are the averaged sdsc proxies the means of specific replicate sets? Compare each proxy's readable-autosome
total with the mean total of candidate replicate sets (mean of tracks => mean of totals).
Also list base tracks that sit on the 0.01 grid (signatures.tsv) to confirm they are the chained adult ub inputs."""
import pandas as pd
P = pd.read_csv("p99.tsv", sep="\t")
pl = P[P.layer == "plotted"]
def mean_T(sid, mem, cond):
    s = pl[(pl.set_id == sid) & (pl.membership == mem) & (pl.condition == cond)]
    return s.T_read.mean(), len(s)
for proxy, cands in (("proxy_mecp2", [("gst_adult_all16", "joint"), ("adult_gst_250917", "own"), ("P13_gst", "own")]),
                     ("proxy_k36me3", [("adult_k36me3", "own")])):
    for cond in ("ctrl", "mut"):
        t = pl[(pl.set_id == proxy) & (pl.condition == cond)].T_read.iloc[0]
        for sid, mem in cands:
            m, n = mean_T(sid, mem, cond)
            print(f"{proxy} {cond}: proxy T={t:.6e}  mean of {n} {sid} T={m:.6e}  ratio={t/m:.6f}")
sig = pd.read_csv("results/signatures.tsv", sep="\t")
g = sig[(sig.layer == "base") & (sig.frac_on_0p01_grid > 0.99)]
print("base tracks on the 0.01 grid:", len(g), sorted(set(g.set_id)), list(g.track))
