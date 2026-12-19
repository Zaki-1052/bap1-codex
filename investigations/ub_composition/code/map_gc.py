# research/investigations/ub_composition/code/map_gc.py
"""Is the 1 Mb quiet-chromatin ub map (specific/ agent) explained by GC content or readable fraction?"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
M = pd.read_csv("specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)]
mean = ub.groupby(["chrom", "mb"]).lr.mean().rename("ub_map")
me1 = M[(M.mark.str.startswith("H3K27me1")) & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean().rename("me1_map")
fai = pd.read_csv("/data2/codex/work/reference_data/mm10.fa.fai", sep="\t", header=None, index_col=0)
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
rows = []
for c in [f"chr{i}" for i in range(1, 20)]:
    L, off, lb, lw = [int(x) for x in fai.loc[c, [1, 2, 3, 4]]]
    with open("/data2/codex/work/reference_data/mm10.fa", "rb") as fh:
        fh.seek(off); raw = fh.read(((L + lb - 1) // lb) * lw)
    s = np.frombuffer(raw, dtype=np.uint8); s = s[(s != 10)][:L]
    up = s & 0xDF
    gc = (up == ord("G")) | (up == ord("C")); at = (up == ord("A")) | (up == ord("T"))
    rf = z[f"rf_{c}"]
    for mb in range(L // 1_000_000 + 1):
        a, b = mb * 1_000_000, min(L, (mb + 1) * 1_000_000)
        g, t = gc[a:b].sum(), at[a:b].sum()
        rows.append({"chrom": c, "mb": mb, "gc": g / max(g + t, 1), "lab_readable": float(rf[a // 50:b // 50].mean()) if b > a else np.nan,
                     "lower_frac": float((s[a:b] >= 97).mean())})
G = pd.DataFrame(rows).set_index(["chrom", "mb"])
D = G.join(mean, how="inner").join(me1, how="left")
out = {k: spearmanr(D.ub_map, D[k], nan_policy="omit")[0] for k in ["gc", "lab_readable", "lower_frac", "me1_map"]}
print("n bins", len(D), {k: round(v, 3) for k, v in out.items()})
# partial: does ub_map relate to me1_map after GC?
import statsmodels.formula.api as smf
D2 = D.dropna()
print(smf.ols("ub_map ~ gc + lab_readable + lower_frac", D2).fit().rsquared.round(3), "R2 of GC/readability/softmask on ub map")
D.to_csv("results/map_gc.tsv", sep="\t")
