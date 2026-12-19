# research/reviews/opus_audit/ring1b_propagation/verify/code/kr_recompute.py
"""Verifier check of RP5. (1) Recompute Astra's flag_ring and the per-pair window log2 ratios and their
between-pair correlations from the auditor's window counts (kr_window_ring_counts.parquet) and Astra's
library totals (acquisition counts_base.tsv 'unique'). (2) Poisson simulation: if every pair shared the
same true per-window mutant/control ratio (the pooled 3 v 3 ratio) and only counting noise differed,
what between-pair correlation of per-pair ratios would arise at the observed depths? Seed 1."""
import numpy as np, pandas as pd
rng = np.random.default_rng(1)
c = pd.read_parquet("/data2/codex/research/reviews/opus_audit/ring1b_propagation/results/kr_window_ring_counts.parquet")
w = pd.read_parquet("/data2/codex/research/investigations/acquisition/results/windows.parquet", columns=["flag_ring", "ring_d", "ring_pool"])
meta = pd.read_csv("/data2/codex/research/investigations/acquisition/results/counts_base.tsv", sep="\t").set_index("sample")
P = {"p1": ("Ring1Bctrl1", "Ring1Bmut1"), "p2": ("Ring1Bctrl2", "Ring1Bmut2"), "p3": ("Ring1Bctrl3", "Ring1Bmut3"), "p4": ("Ring1Bctrl4", "Ring1Bmut4")}
libs = [x for v in P.values() for x in v]
size = meta.loc[libs, "unique"].astype(float)
cpm = lambda df, l: df[l] * 1e6 / size[l]
def d(df, cs, ms):
    return np.log2((pd.concat([cpm(df, m) for m in ms], axis=1).mean(axis=1) + .25) / (pd.concat([cpm(df, x) for x in cs], axis=1).mean(axis=1) + .25))
c6, m6 = [P[p][0] for p in ["p1", "p2", "p3"]], [P[p][1] for p in ["p1", "p2", "p3"]]
d6 = d(c, c6, m6); pool6 = c[c6 + m6].sum(axis=1)
flag = (pool6 >= 10) & (d6 > .5)
print("max |d6 - ring_d|", float(np.abs(d6 - w.ring_d).max()), " flag_ring identical:", bool(np.array_equal(flag.values, w.flag_ring.values)), " n flag", int(flag.sum()))
sel = pool6 >= 10
obs = pd.DataFrame({p: d(c[sel], [a], [b]) for p, (a, b) in P.items()})
print("observed between-pair correlations (pool6>=10, n=%d):" % sel.sum()); print(obs.corr().round(3).to_string())
# simulation: shared truth = pooled 3v3 ratio; control rate = mean control CPM of the six; each library Poisson
x = c[sel]
ctrl_cpm = pd.concat([cpm(x, l) for l in c6], axis=1).mean(axis=1).to_numpy()
ratio = 2 ** d6[sel].clip(-3, 3).to_numpy()
sims = []
for it in range(5):
    sim = {}
    for p, (a, b) in P.items():
        ka = rng.poisson(ctrl_cpm * size[a] / 1e6); kb = rng.poisson(ctrl_cpm * ratio * size[b] / 1e6)
        sim[p] = np.log2((kb * 1e6 / size[b] + .25) / (ka * 1e6 / size[a] + .25))
    S = pd.DataFrame(sim).corr()
    sims.append(S.where(np.triu(np.ones(S.shape), 1).astype(bool)).stack().values)
sims = np.array(sims)
print("simulated between-pair correlations under a shared true ratio + Poisson noise: min %.3f median %.3f max %.3f" % (sims.min(), np.median(sims), sims.max()))
