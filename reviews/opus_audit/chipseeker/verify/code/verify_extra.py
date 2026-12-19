# reviews/opus_audit/chipseeker/verify/code/verify_extra.py
"""Further independent checks for the chipseeker verification:
 1. Exact promoter-window bounds from the lab's own distanceToTSS (signed), W3-10d.
 2. +-3 kb promoter shares recomputed as |distanceToTSS| <= 3000 (ChIPseeker 1.42.1 assigns 'Promoter'
    from the nearest-feature distance, with Promoter first in the default priority), compared with the
    auditor's +-3 kb ChIPseeker rerun.
 3. Width-adjusted promoter odds ratios (logistic, chromosome-clustered SE) for 1D and S6D.
 4. S6D after dropping the ATAC rows whose 401 bp window is merged or centred outside its own peak.
 5. 3C cross-age total-variation distances (adult down vs P12 down; adult up vs P12 up), paired
    leave-one-chromosome-out jackknife.
Usage: python -I verify_extra.py"""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

IN = Path("/data2/codex/work/scratch/opus_audit/chipseeker_verify/inputs")
RES = Path("/data2/codex/research/reviews/opus_audit/chipseeker/verify/results")
CHR = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
CATS = ["Promoter", "ExonUTR", "Intron", "Distal"]


def coarse(a):
    a = a.astype(str)
    out = np.full(len(a), "OTHER", dtype=object)
    out[a.str.startswith("Promoter")] = "Promoter"
    out[a.str.startswith("5' UTR") | a.str.startswith("3' UTR") | a.str.startswith("Exon")] = "ExonUTR"
    out[a.str.startswith("Intron")] = "Intron"
    out[a.str.startswith("Distal Intergenic") | a.str.startswith("Downstream")] = "Distal"
    return out


def load(lab, chrom_filter=True):
    x = pd.read_parquet(IN / f"{lab}.parquet")
    x["cls"] = np.where(x.FDR < .05, np.where(x.Fold > 0, "up", "down"), "unchanged")
    x["cat"] = coarse(x.annotation)
    x["prom1"] = x.cat.eq("Promoter").astype(int)
    x["prom3"] = (x.distanceToTSS.abs() <= 3000).astype(int)
    x["lw"] = np.log10(x.Peak_End - x.Peak_Start + 1)
    return x[x.seqnames.isin(CHR)].copy() if chrom_filter else x


def pct(d, cls, col="prom1"):
    return 100 * d.loc[d.cls == cls, col].mean()


def jk(df, fn):
    est = fn(df)
    th = np.array([fn(df[df.seqnames != c]) for c in CHR if (df.seqnames == c).any()])
    g = len(th); se = np.sqrt((g - 1) / g * ((th - th.mean()) ** 2).sum())
    return est, est - 1.96 * se, est + 1.96 * se


rows = []
def rec(check, label, quantity, est, lo=np.nan, hi=np.nan, note=""):
    rows.append(dict(check=check, label=label, quantity=quantity, est=est, lo=lo, hi=hi, note=note))
    print(f"[{check}] {label:16s} {quantity:55s} {est:9.4f} [{lo:.4f}, {hi:.4f}] {note}")


LABELS = ["adult_H2AK119ub", "adult_H3K27ac", "adult_H3K27me3", "adult_ATAC",
          "P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3"]
# 1. signed bounds of the promoter window (all chromosomes, as written by the lab)
for lab in LABELS:
    x = load(lab, chrom_filter=False)
    isp = x.cat.eq("Promoter"); d = x.distanceToTSS
    rec(1, lab, "promoter min distanceToTSS", d[isp].min())
    rec(1, lab, "promoter max distanceToTSS", d[isp].max())
    rec(1, lab, "non-promoter rows with -1999<=d<=1999", int((~isp & (d.abs() <= 1999)).sum()))
    rec(1, lab, "non-promoter rows with 1000<|d|<=1100", int((~isp & (d.abs() > 1000) & (d.abs() <= 1100)).sum()))
    rec(1, lab, "non-promoter rows with |d|<=1000", int((~isp & (d.abs() <= 1000)).sum()))

# 2. +-3 kb shares via |d|<=3000
aud = pd.read_csv("/data2/codex/research/reviews/opus_audit/chipseeker/results/reproduction.tsv", sep="\t")
for lab in LABELS:
    x = load(lab, chrom_filter=False)
    a = aud[(aud.label == lab) & (aud.tss == 3000)]
    rec(2, lab, "rows with |d|<=3000 (all chroms)", int(x.prom3.sum()),
        note=f"auditor ChIPseeker +-3kb promoter = {int(a.new_promoter.iloc[0])}")
d = load("adult_H2AK119ub")
e = jk(d, lambda q: pct(q, "down", "prom3") - pct(q, "unchanged", "prom3"))
rec(2, "adult_H2AK119ub", "+-3kb promoter down-unchanged (pts)", *e)
e = jk(d, lambda q: pct(q, "up", "prom3") - pct(q, "unchanged", "prom3"))
rec(2, "adult_H2AK119ub", "+-3kb promoter up-unchanged (pts)", *e)
d = load("adult_ATAC")
e = jk(d, lambda q: pct(q, "up", "prom3") - pct(q, "unchanged", "prom3"))
rec(2, "adult_ATAC", "+-3kb promoter up-unchanged (pts)", *e)

# 3. width-adjusted odds ratios, unchanged as reference, chromosome-clustered SEs
for lab, geom_note in [("adult_H2AK119ub", "lab summit, full-peak width covariate"),
                       ("adult_ATAC", "lab summit, full-peak width covariate")]:
    d = load(lab).reset_index(drop=True)
    d["cls"] = pd.Categorical(d.cls, categories=["unchanged", "up", "down"])
    grp = pd.factorize(d.seqnames)[0]
    for f in ["prom1 ~ cls", "prom1 ~ cls + lw + I(lw**2)"]:
        m = smf.logit(f, d).fit(disp=0, cov_type="cluster", cov_kwds={"groups": grp})
        for t in ["cls[T.up]", "cls[T.down]"]:
            b = m.params[t]; s = m.bse[t]
            rec(3, lab, f"OR {t} | {f}", np.exp(b), np.exp(b - 1.96 * s), np.exp(b + 1.96 * s), geom_note)
    med = d.groupby("cls", observed=True).lw.median().map(lambda v: 10 ** v)
    for k, v in med.items():
        rec(3, lab, f"median full-peak width {k} (bp)", v)

# 4. S6D after dropping merged / off-centre ATAC windows
d = load("adult_ATAC")
bad = ((d.end - d.start + 1) != 401) | (d.start + 200 < d.Peak_Start) | (d.start + 200 > d.Peak_End) | \
      (d.seqnames != d.Peak_Chr)
rec(4, "adult_ATAC", "rows flagged merged or off-centre", int(bad.sum()))
dd = d[~bad]
for cls in ["up", "down", "unchanged"]:
    rec(4, "adult_ATAC", f"promoter share {cls} after drop (n={int((dd.cls == cls).sum())})", pct(dd, cls))
e = jk(dd, lambda q: pct(q, "up") - pct(q, "unchanged"))
rec(4, "adult_ATAC", "after drop: promoter up-unchanged (pts)", *e)

# 5. 3C cross-age TV distance, paired chromosome jackknife
A = load("adult_H3K27me3"); P = load("P12_H3K27me3")


def tv2(a, b, ca, cb):
    pa = a[a.cls == ca].cat.value_counts(normalize=True).reindex(CATS, fill_value=0)
    pb = b[b.cls == cb].cat.value_counts(normalize=True).reindex(CATS, fill_value=0)
    return 0.5 * (pa - pb).abs().sum()


for (ca, cb, nm) in [("down", "down", "adult down vs P12 down"), ("up", "up", "adult up vs P12 up"),
                     ("unchanged", "unchanged", "adult unch vs P12 unch"),
                     ("down", "unchanged", "adult down vs adult unch (same-age ref)")]:
    if nm.endswith("(same-age ref)"):
        fn = lambda a, b: tv2(a, a, "down", "unchanged")
    else:
        fn = lambda a, b, ca=ca, cb=cb: tv2(a, b, ca, cb)
    est = fn(A, P)
    th = np.array([fn(A[A.seqnames != c], P[P.seqnames != c]) for c in CHR])
    g = len(th); se = np.sqrt((g - 1) / g * ((th - th.mean()) ** 2).sum())
    rec(5, "H3K27me3", f"TV {nm}", est, est - 1.96 * se, est + 1.96 * se,
        "TV is biased upward by sampling noise; jackknife interval is approximate")

pd.DataFrame(rows).to_csv(RES / "extra_checks.tsv", sep="\t", index=False)
