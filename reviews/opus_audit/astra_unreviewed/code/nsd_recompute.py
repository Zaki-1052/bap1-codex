# research/reviews/opus_audit/astra_unreviewed/code/nsd_recompute.py
"""Blind L1 recomputation of nsd_check headline numbers from nsd_check/results/windows.parquet.
Definitions (nsd_check/README.md, methods.md): complete window = every original lab dyad encoded on
both strands in both tracks (shared == n); units 100 x mean deposited score (ncwt_raw/ncko_raw are
per-window means on 0-1); equal weight per window; first assignment (screen 11).
Groups: gain11, loss11; KR only = flag_both & ~flag_ac_loss; Ac only = flag_ac_loss & ~flag_both;
neither = flag_neither & ~flag_ac_loss (neither increase, no H3K27ac loss).
Interval: delete-one-autosome jackknife, t(18), weights renormalized within arm.
"""
import numpy as np, pandas as pd
from scipy import stats
R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
w = pd.read_parquet(f"{R}/nsd_check/results/windows.parquet")
w["complete"] = (w.shared == w.n) & (w.aligned == w.n)
w["chg"] = 100 * (w.ncko_raw - w.ncwt_raw)
def jk(fn):
    full = fn(np.ones(len(w), bool)); cs = [f"chr{i}" for i in range(1, 20)]
    loo = np.array([fn(w.chrom.values != c) for c in cs]); k = len(loo)
    se = np.sqrt((k - 1) / k * ((loo - loo.mean()) ** 2).sum()); t = stats.t.ppf(.975, k - 1)
    return full, full - t * se, full + t * se
groups = {
    "normal_gain": w.gain11,
    "normal_loss": w.loss11,
    "gain_KR_only": w.gain11 & w.flag_both & ~w.flag_ac_loss,
    "gain_Ac_only": w.gain11 & w.flag_ac_loss & ~w.flag_both,
    "gain_neither": w.gain11 & w.flag_neither & ~w.flag_ac_loss,
}
rows = []
for g, m in groups.items():
    m = m.values.astype(bool); c = m & w.complete.values
    est = jk(lambda k: w.chg.values[c & k].mean())
    rows.append(dict(group=g, complete=int(c.sum()), nominated=int(m.sum()), control=100 * w.ncwt_raw[c].mean(),
                     cKO=100 * w.ncko_raw[c].mean(), change=est[0], lo=est[1], hi=est[2],
                     lower=int((w.chg[c] < 0).sum()), equal=int((w.chg[c] == 0).sum()), higher=int((w.chg[c] > 0).sum())))
res = pd.DataFrame(rows)
kr = (groups["gain_KR_only"] & w.complete).values; ac = (groups["gain_Ac_only"] & w.complete).values
d = jk(lambda k: w.chg.values[kr & k].mean() - w.chg.values[ac & k].mean())
g_l = jk(lambda k: w.chg.values[(groups["normal_gain"] & w.complete).values & k].mean() - w.chg.values[(groups["normal_loss"] & w.complete).values & k].mean())
res.to_csv(f"{OUT}/nsd_L1.tsv", sep="\t", index=False, float_format="%.4f")
print(res.round(2).to_string())
print("KR - Ac: %.2f [%.2f, %.2f]" % d)
print("gain - loss: %.2f [%.2f, %.2f]" % g_l)
