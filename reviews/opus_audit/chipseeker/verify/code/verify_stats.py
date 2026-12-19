# reviews/opus_audit/chipseeker/verify/code/verify_stats.py
"""Independent re-computation (written without reading the auditor's stats.py) of the category
fractions and contrasts behind findings W3-10a-d, from the lab's own workbook `annotation` column.
Classes: up = FDR<0.05 & Fold>0, down = FDR<0.05 & Fold<0, unchanged = otherwise (Fold = Conc_mut - Conc_ctrl).
Categories (coarse): Promoter = 'Promoter*'; ExonUTR = 5'UTR, 3'UTR, Exon; Intron; Distal = Distal Intergenic
+ Downstream. Chromosomes chr1-19 + chrX. Intervals: leave-one-chromosome-out jackknife (normal, 1.96 SE),
peaks as units (not animals). Usage: python -I verify_stats.py"""
from pathlib import Path
import numpy as np
import pandas as pd

IN = Path("/data2/codex/work/scratch/opus_audit/chipseeker_verify/inputs")
RES = Path("/data2/codex/research/reviews/opus_audit/chipseeker/verify/results")
LABELS = ["adult_H2AK119ub", "adult_H3K27ac", "adult_H3K27me3", "adult_ATAC",
          "P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3"]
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


def load(lab):
    x = pd.read_parquet(IN / f"{lab}.parquet")
    x["cls"] = np.where(x.FDR < .05, np.where(x.Fold > 0, "up", "down"), "unchanged")
    x["cat"] = coarse(x.annotation)
    return x


def jk(df, fn):
    """fn(df) -> scalar; leave-one-chromosome-out jackknife CI."""
    est = fn(df)
    chrs = [c for c in CHR if (df.seqnames == c).any()]
    th = np.array([fn(df[df.seqnames != c]) for c in chrs])
    g = len(th)
    se = np.sqrt((g - 1) / g * ((th - th.mean()) ** 2).sum())
    return est, est - 1.96 * se, est + 1.96 * se


def share(df, cls, cat):
    d = df[df.cls == cls]
    return 100 * (d.cat == cat).mean()


def diff(cls1, cls2, cat):
    return lambda d: share(d, cls1, cat) - share(d, cls2, cat)


def logor_down_prom(d):
    p = d.cat == "Promoter"; dn = d.cls == "down"
    a = (p & dn).sum(); b = (p & ~dn).sum(); c = (~p & dn).sum(); e = (~p & ~dn).sum()
    return np.log(a * e / (b * c))


def logor_up_prom(d):
    p = d.cat == "Promoter"; up = d.cls == "up"
    a = (p & up).sum(); b = (p & ~up).sum(); c = (~p & up).sum(); e = (~p & ~up).sum()
    return np.log(a * e / (b * c))


def tv(d, cls1="down", cls2="unchanged", cats=CATS):
    a = d[d.cls == cls1].cat.value_counts(normalize=True).reindex(cats, fill_value=0)
    b = d[d.cls == cls2].cat.value_counts(normalize=True).reindex(cats, fill_value=0)
    return 0.5 * (a - b).abs().sum()


lines = []
def rep(*a):
    s = " ".join(str(v) for v in a); print(s); lines.append(s)

data = {}
checks = []
for lab in LABELS:
    x = load(lab)
    # --- W3-10d: promoter window checks on the lab's own labels ---
    labs = sorted(x.annotation.astype(str).str.replace(r"\s*\(.*", "", regex=True).unique())
    prom_labels = sorted(x.annotation[x.annotation.astype(str).str.startswith("Promoter")].unique())
    ad = x.distanceToTSS.abs()
    isp = x.annotation.astype(str).str.startswith("Promoter")
    checks.append(dict(label=lab, rows=len(x), promoter_labels="|".join(prom_labels),
                       n_prom=int(isp.sum()), prom_absdist_max=int(ad[isp].max()),
                       nonprom_absdist_le1000=int((~isp & (ad <= 1000)).sum()),
                       nonprom_absdist_1000_3000=int((~isp & (ad > 1000) & (ad <= 3000)).sum()),
                       other_cat_rows=int((x.cat == "OTHER").sum()),
                       chroms_outside=int((~x.seqnames.isin(CHR)).sum()),
                       win_not_401=int((x.end - x.start + 1 != 401).sum()),
                       centre_outside_peak=int(((x.start + 200 < x.Peak_Start) | (x.start + 200 > x.Peak_End) |
                                               (x.seqnames != x.Peak_Chr)).sum())))
    data[lab] = x[x.seqnames.isin(CHR)].copy()
ck = pd.DataFrame(checks)
ck.to_csv(RES / "window_checks.tsv", sep="\t", index=False)
rep(ck.to_string())

# --- category counts per class ---
rows = []
for lab, d in data.items():
    for cls in ["up", "down", "unchanged", "all"]:
        dd = d if cls == "all" else d[d.cls == cls]
        vc = dd.cat.value_counts()
        for cat in CATS:
            rows.append(dict(label=lab, cls=cls, cat=cat, n=int(vc.get(cat, 0)), N=len(dd),
                             pct=round(100 * vc.get(cat, 0) / len(dd), 2)))
cnt = pd.DataFrame(rows)
cnt.to_csv(RES / "counts_coarse.tsv", sep="\t", index=False)

out = []
def add(name, lab, fn):
    e, lo, hi = jk(data[lab], fn)
    out.append(dict(quantity=name, label=lab, est=round(e, 3), lo=round(lo, 3), hi=round(hi, 3)))
    rep(f"{lab:16s} {name:45s} {e:8.3f} [{lo:.3f}, {hi:.3f}]")

# 1D
d = data["adult_H2AK119ub"]
p = d.cat == "Promoter"
rep("1D promoter: down", int((p & (d.cls == 'down')).sum()), "/", int(p.sum()), " other down",
    int((~p & (d.cls == 'down')).sum()), "/", int((~p).sum()),
    " promoter up", int((p & (d.cls == 'up')).sum()), " classes", d.cls.value_counts().to_dict())
add("logOR down at promoter (vs all other)", "adult_H2AK119ub", logor_down_prom)
add("promoter down-unchanged (pts)", "adult_H2AK119ub", diff("down", "unchanged", "Promoter"))
add("promoter up-unchanged (pts)", "adult_H2AK119ub", diff("up", "unchanged", "Promoter"))
add("promoter down-up (pts)", "adult_H2AK119ub", diff("down", "up", "Promoter"))
add("distal up-unchanged (pts)", "adult_H2AK119ub", diff("up", "unchanged", "Distal"))
add("exonUTR down-unchanged (pts)", "adult_H2AK119ub", diff("down", "unchanged", "ExonUTR"))
add("mean Fold at promoter", "adult_H2AK119ub", lambda q: q[q.cat == "Promoter"].Fold.mean())
# S6D
d = data["adult_ATAC"]
add("promoter up-unchanged (pts)", "adult_ATAC", diff("up", "unchanged", "Promoter"))
add("promoter up-down (pts)", "adult_ATAC", diff("up", "down", "Promoter"))
add("logOR up at promoter (vs all other)", "adult_ATAC", logor_up_prom)
add("distal up-unchanged (pts)", "adult_ATAC", diff("up", "unchanged", "Distal"))
for cat in CATS:
    add(f"mean Fold at {cat}", "adult_ATAC", lambda q, c=cat: q[q.cat == c].Fold.mean())
rep("ATAC fraction Fold<0 at promoter", round(100 * (d[d.cat == 'Promoter'].Fold < 0).mean(), 2),
    "of", int((d.cat == 'Promoter').sum()))
# 2D / S3D
add("distal down-unchanged (pts)", "adult_H3K27ac", diff("down", "unchanged", "Distal"))
add("distal down-unchanged (pts)", "P12_H3K27ac", diff("down", "unchanged", "Distal"))
add("promoter up-down (pts)", "P12_H3K27ac", diff("up", "down", "Promoter"))
# 3C
for lab in ["adult_H3K27me3", "P12_H3K27me3"]:
    add("TV down vs unchanged (4 cats)", lab, lambda q: tv(q, "down", "unchanged"))
    add("TV up vs unchanged (4 cats)", lab, lambda q: tv(q, "up", "unchanged"))
    add("intron down-unchanged (pts)", lab, diff("down", "unchanged", "Intron"))
    add("promoter down-unchanged (pts)", lab, diff("down", "unchanged", "Promoter"))
    add("promoter up-unchanged (pts)", lab, diff("up", "unchanged", "Promoter"))

# 3C cross-age: adult minus P12 share; independent samples -> jackknife per age, combine SE
def cross(cls, cat):
    a = jk(data["adult_H3K27me3"], lambda q: share(q, cls, cat))
    b = jk(data["P12_H3K27me3"], lambda q: share(q, cls, cat))
    sa = (a[2] - a[1]) / 3.92; sb = (b[2] - b[1]) / 3.92
    e = a[0] - b[0]; se = np.hypot(sa, sb)
    out.append(dict(quantity=f"cross-age adult-P12 {cls} {cat} (pts)", label="H3K27me3", est=round(e, 3),
                    lo=round(e - 1.96 * se, 3), hi=round(e + 1.96 * se, 3)))
    rep(f"cross-age {cls} {cat}: adult {a[0]:.2f} P12 {b[0]:.2f} diff {e:.2f} [{e-1.96*se:.2f}, {e+1.96*se:.2f}]")
for cls in ["up", "down", "unchanged"]:
    for cat in ["Promoter", "Distal", "Intron"]:
        cross(cls, cat)
pd.DataFrame(out).to_csv(RES / "contrasts_verify.tsv", sep="\t", index=False)
rep(cnt[cnt.label.isin(["adult_H2AK119ub", "adult_ATAC", "adult_H3K27ac", "adult_H3K27me3", "P12_H3K27me3"])]
    .pivot_table(index=["label", "cat"], columns="cls", values=["n", "pct"]).to_string())
(RES / "verify_stats_summary.txt").write_text("\n".join(lines) + "\n")
