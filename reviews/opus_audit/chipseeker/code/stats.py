# reviews/opus_audit/chipseeker/code/stats.py
"""Category fractions, contrasts and checks for the ChIPseeker panels 1D, 2D, 3C, S3D, S6D.
Units: tested DiffBind peaks (not animals). Intervals: Wilson for single fractions; leave-one-chromosome-out
jackknife (normal approximation) for contrasts, because neighbouring peaks are not independent.
Inputs: <scratch>/regions.tsv.gz, <scratch>/annotated.tsv.gz. Outputs in results/."""
from pathlib import Path
import numpy as np, pandas as pd
from statsmodels.stats.proportion import proportion_confint
import statsmodels.formula.api as smf

S = Path("/data2/codex/work/scratch/opus_audit/chipseeker")
R = Path(__file__).resolve().parents[1] / "results"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
FINE = ["Promoter", "5' UTR", "3' UTR", "1st Exon", "Other Exon", "1st Intron", "Other Intron", "Downstream", "Distal Intergenic"]
COARSE = {"Promoter": "Promoter", "5' UTR": "Exon/UTR", "3' UTR": "Exon/UTR", "1st Exon": "Exon/UTR", "Other Exon": "Exon/UTR",
          "1st Intron": "Intron", "Other Intron": "Intron", "Downstream": "Downstream/Intergenic",
          "Distal Intergenic": "Downstream/Intergenic"}
CLASSES = ["up", "down", "invariant"]


def fine(a):
    a = a.fillna("NA").astype(str)
    f = np.select([a.str.startswith("Promoter"), a.str.startswith("5' UTR"), a.str.startswith("3' UTR"),
                   a.str.startswith("Exon") & a.str.contains(r"exon 1 of"), a.str.startswith("Exon"),
                   a.str.startswith("Intron") & a.str.contains(r"intron 1 of"), a.str.startswith("Intron"),
                   a.str.startswith("Downstream"), a.str.startswith("Distal Intergenic")], FINE, "NA")
    return f


def top(a):
    return a.fillna("NA").astype(str).str.replace(r" \(.*", "", regex=True)


def load():
    r = pd.read_csv(S / "regions.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
    r["uid"] = np.arange(1, len(r) + 1)
    a = pd.read_csv(S / "annotated.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
    m = a.merge(r, on="uid", how="left", validate="m:1")
    assert m.label.notna().all()
    lost = r.uid.nunique() * 2 - len(a)
    print("rows not returned by annotatePeak (uid x tss):", lost)
    m["fine"] = fine(m.annotation)
    m["coarse"] = m.fine.map(COARSE).fillna("NA")
    m["promoter_any"] = (m.fine == "Promoter").astype(int)
    m["distal"] = (m.fine == "Distal Intergenic").astype(int)
    return r, m


def reproduction(m):
    x = m[(m.geometry == "lab_summit")].copy()
    x["lab_top"], x["new_top"] = top(x.lab_annotation), top(x.annotation)
    out = []
    for (lab, tss), g in x.groupby(["label", "tss"]):
        out.append(dict(label=lab, tss=tss, n=len(g), top_agree=int((g.lab_top == g.new_top).sum()),
                        exact_agree=int((g.lab_annotation.astype(str) == g.annotation.astype(str)).sum()),
                        lab_promoter=int((g.lab_top == "Promoter").sum()), new_promoter=int((g.new_top == "Promoter").sum())))
    o = pd.DataFrame(out)
    o["top_agree_frac"] = o.top_agree / o.n
    return o, x


def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson") if n > 0 else (np.nan, np.nan)
    return lo, hi


def fractions(m, bincol):
    cats = FINE if bincol == "fine" else sorted(set(COARSE.values()))
    out = []
    for key, g in m.groupby(["gen", "label", "geometry", "tss", "chromset"]):
        for cl, h in [("all", g)] + [(c, g[g.cls == c]) for c in CLASSES]:
            n = len(h)
            vc = h[bincol].value_counts()
            for c in cats:
                k = int(vc.get(c, 0))
                lo, hi = wilson(k, n)
                out.append(dict(zip(["gen", "label", "geometry", "tss", "chromset"], key), cls=cl, category=c, k=k, n=n,
                                frac=k / n if n else np.nan, lo=lo, hi=hi))
    return pd.DataFrame(out)


def jack(counts_by_chrom, stat):
    """counts_by_chrom: dict chrom -> array; stat(total_array) -> float. Leave-one-chromosome-out jackknife."""
    keys = list(counts_by_chrom)
    tot = sum(counts_by_chrom[k] for k in keys)
    est = stat(tot)
    reps = np.array([stat(tot - counts_by_chrom[k]) for k in keys])
    n = len(keys)
    se = np.sqrt((n - 1) / n * np.sum((reps - reps.mean()) ** 2))
    return est, se, est - 1.96 * se, est + 1.96 * se


def contrasts(m, bincol="coarse"):
    """For each category: share among down/up/invariant/all; differences; log OR of being down (up) for peaks in the
    category versus outside it (the tested-background reading); P(down|cat), P(up|cat)."""
    cats = sorted(m[bincol].unique())
    out = []
    for key, g in m.groupby(["gen", "label", "geometry", "tss", "chromset"]):
        tab = {ch: np.array([[((h.cls == cl) & (h[bincol] == c)).sum() for c in cats] for cl in CLASSES], float)
               for ch, h in g.groupby("chr")}
        for j, c in enumerate(cats):
            def share(t, i):
                return t[i, j] / t[i].sum()
            def share_all(t):
                return t[:, j].sum() / t.sum()
            def p_cls(t, i):
                return t[i, j] / t[:, j].sum()
            def logor(t, i):  # odds of class i inside category vs outside category
                a = t[i, j] + .5; b = t[:, j].sum() - t[i, j] + .5
                c_ = t[i].sum() - t[i, j] + .5; d = t.sum() - t[:, j].sum() - (t[i].sum() - t[i, j]) + .5
                return np.log(a / b) - np.log(c_ / d)
            tot = sum(tab.values())
            rec = dict(zip(["gen", "label", "geometry", "tss", "chromset"], key), category=c, bins=bincol,
                       n_up=int(tot[0].sum()), n_down=int(tot[1].sum()), n_inv=int(tot[2].sum()),
                       k_up=int(tot[0, j]), k_down=int(tot[1, j]), k_inv=int(tot[2, j]))
            for nm, f in [("share_up", lambda t: share(t, 0)), ("share_down", lambda t: share(t, 1)),
                          ("share_inv", lambda t: share(t, 2)), ("share_all", share_all),
                          ("down_minus_up", lambda t: share(t, 1) - share(t, 0)),
                          ("down_minus_inv", lambda t: share(t, 1) - share(t, 2)),
                          ("up_minus_inv", lambda t: share(t, 0) - share(t, 2)),
                          ("down_minus_all", lambda t: share(t, 1) - share_all(t)),
                          ("up_minus_all", lambda t: share(t, 0) - share_all(t)),
                          ("p_down_given_cat", lambda t: p_cls(t, 1)), ("p_up_given_cat", lambda t: p_cls(t, 0)),
                          ("logOR_down_in_cat", lambda t: logor(t, 1)), ("logOR_up_in_cat", lambda t: logor(t, 0))]:
                est, se, lo, hi = jack(tab, f)
                rec[nm], rec[nm + "_lo"], rec[nm + "_hi"] = est, lo, hi
            out.append(rec)
    return pd.DataFrame(out)


def fold_by_category(m, bincol="coarse"):
    out = []
    for key, g in m.groupby(["gen", "label", "geometry", "tss", "chromset"]):
        for c, h in g.groupby(bincol):
            by = {ch: np.array([hh.Fold.sum(), len(hh), (hh.Fold < 0).sum()], float) for ch, hh in h.groupby("chr")}
            mean, _, lo, hi = jack(by, lambda t: t[0] / t[1])
            neg, _, nlo, nhi = jack(by, lambda t: t[2] / t[1])
            out.append(dict(zip(["gen", "label", "geometry", "tss", "chromset"], key), category=c, n=len(h),
                            mean_Fold=mean, mean_lo=lo, mean_hi=hi, frac_Fold_negative=neg, neg_lo=nlo, neg_hi=nhi,
                            median_Fold=h.Fold.median()))
    return pd.DataFrame(out)


def width_adjusted(m):
    """Full peaks: does the class difference in promoter overlap survive adjustment for peak width?"""
    out = []
    x = m[(m.geometry.isin(["fullpeak", "summit_1to1"])) & (m.chromset == "chr1-19,X")]
    for (lab, geo, tss), g in x.groupby(["label", "geometry", "tss"]):
        g = g.assign(lw=np.log10(g.peak_width), cls=pd.Categorical(g.cls, ["invariant", "up", "down"]))
        for y in ["promoter_any", "distal"]:
            for formula in [f"{y} ~ C(cls)", f"{y} ~ C(cls) + lw + I(lw**2)"]:
                try:
                    f = smf.logit(formula, g).fit(disp=0, cov_type="cluster", cov_kwds={"groups": pd.factorize(g.chr)[0]})
                except Exception as e:  # report, do not hide
                    out.append(dict(label=lab, geometry=geo, tss=tss, outcome=y, model=formula, error=str(e)))
                    continue
                for term in ["C(cls)[T.up]", "C(cls)[T.down]"]:
                    ci = f.conf_int().loc[term]
                    out.append(dict(label=lab, geometry=geo, tss=tss, outcome=y, model=formula, term=term,
                                    logOR=f.params[term], lo=ci[0], hi=ci[1]))
    return pd.DataFrame(out)


def widths(m):
    x = m[(m.geometry == "fullpeak") & (m.tss == 1000) & (m.chromset == "chr1-19,X")]
    return x.groupby(["label", "cls"]).peak_width.describe(percentiles=[.25, .5, .75]).reset_index()


if __name__ == "__main__":
    r, m = load()
    rep, x = reproduction(m)
    rep.to_csv(R / "reproduction.tsv", sep="\t", index=False)
    print(rep.to_string(index=False))
    # mismatches for inspection
    mm = x[(x.tss == 1000) & (x.lab_top != x.new_top)]
    mm[["label", "chr", "start", "end", "cls", "lab_annotation", "annotation", "distanceToTSS"]].to_csv(
        R / "reproduction_mismatches_tss1000.tsv", sep="\t", index=False)
    base = m[m.chr.isin(CHROMS)].copy()
    base["chromset"] = "chr1-19,X"
    auto = base[base.chr != "chrX"].copy()
    auto["chromset"] = "chr1-19"
    # ATAC/others: drop rows whose lab window was not their own summit window (summit_1to1 replaced)
    flagged = set(m[(m.geometry == "summit_1to1") & (m.replaced == 1)][["label", "row"]].itertuples(index=False, name=None))
    clean = base[(base.geometry == "lab_summit") & ~pd.Series(list(zip(base.label, base.row)), index=base.index).isin(flagged)].copy()
    clean["geometry"] = "lab_summit_excl_flagged"
    allm = pd.concat([base, auto, clean], ignore_index=True)
    print("excluded flagged rows:", len(flagged))
    for b in ["fine", "coarse"]:
        fr = fractions(allm, b)
        fr.to_csv(R / f"fractions_{b}.tsv.gz", sep="\t", index=False)
    ct = pd.concat([contrasts(allm, "coarse"), contrasts(allm, "fine")], ignore_index=True)
    ct.to_csv(R / "contrasts.tsv.gz", sep="\t", index=False)
    fold_by_category(allm, "coarse").to_csv(R / "fold_by_category.tsv", sep="\t", index=False)
    width_adjusted(allm).to_csv(R / "width_adjusted.tsv", sep="\t", index=False)
    widths(allm).to_csv(R / "peak_widths.tsv", sep="\t", index=False)
    print("done")
