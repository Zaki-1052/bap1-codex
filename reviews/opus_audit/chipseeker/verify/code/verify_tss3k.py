# reviews/opus_audit/chipseeker/verify/code/verify_tss3k.py
"""+-3 kb sensitivity from the lab's own distanceToTSS: rows with |d|<=3000 relabelled Promoter (ChIPseeker
assigns Promoter from the nearest-feature distance and gives it top priority), other labels unchanged.
Reports 1D promoter log OR for a loss and 3C adult H3K27me3 down-vs-unchanged TV and intron excess.
Usage: python -I verify_tss3k.py"""
import numpy as np, pandas as pd
IN = "/data2/codex/work/scratch/opus_audit/chipseeker_verify/inputs/"
CHR = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
CATS = ["Promoter", "ExonUTR", "Intron", "Distal"]
def load(lab):
    x = pd.read_parquet(IN + lab + ".parquet"); x = x[x.seqnames.isin(CHR)].copy()
    a = x.annotation.astype(str)
    c = np.where(a.str.startswith("Promoter"), "Promoter", np.where(a.str.startswith("Intron"), "Intron",
        np.where(a.str.startswith("Distal") | a.str.startswith("Downstream"), "Distal", "ExonUTR")))
    c = np.where(x.distanceToTSS.abs() <= 3000, "Promoter", c)
    x["cat"] = c; x["cls"] = np.where(x.FDR < .05, np.where(x.Fold > 0, "up", "down"), "unchanged"); return x
def jk(d, f):
    e = f(d); th = np.array([f(d[d.seqnames != c]) for c in CHR]); g = len(th)
    se = np.sqrt((g - 1) / g * ((th - th.mean()) ** 2).sum()); return round(e, 4), round(e - 1.96 * se, 4), round(e + 1.96 * se, 4)
def lor(d):
    p = d.cat == "Promoter"; dn = d.cls == "down"
    return np.log(((p & dn).sum() * (~p & ~dn).sum()) / ((p & ~dn).sum() * (~p & dn).sum()))
def sh(d, cls, cat): return 100 * (d[d.cls == cls].cat == cat).mean()
def tv(d):
    a = d[d.cls == "down"].cat.value_counts(normalize=True).reindex(CATS, fill_value=0)
    b = d[d.cls == "unchanged"].cat.value_counts(normalize=True).reindex(CATS, fill_value=0)
    return 0.5 * (a - b).abs().sum()
u = load("adult_H2AK119ub"); m = load("adult_H3K27me3"); p = load("P12_H3K27me3")
print("1D +-3kb logOR down at promoter", jk(u, lor))
print("3C adult +-3kb TV down vs unchanged", jk(m, tv))
print("3C adult +-3kb intron down-unchanged", jk(m, lambda q: sh(q, "down", "Intron") - sh(q, "unchanged", "Intron")))
print("3C P12 +-3kb TV down vs unchanged", jk(p, tv))
