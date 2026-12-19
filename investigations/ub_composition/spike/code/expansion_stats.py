# expansion_stats.py: per-library log2(mouse/E. coli) and the replicate and date-paired summaries for the
# adult H2AK119ub and H3K27me1 expansion. Primary count: raw masked E. coli pairs (margin >= 12, MAPQ >= 30,
# outside the lac/rrn/IS mask). Mouse denominator: concordant mm10 rate on every 4th trimmed pair x trimmed pairs.
# Usage: python -I expansion_stats.py <library_summary.tsv> <expansion_libraries.tsv> <pilot_library_summary.tsv> <out_dir>
import sys, math, os
import numpy as np, pandas as pd
from scipy import stats

SUMM, TAB, PILOT, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
s = pd.read_csv(SUMM, sep="\t")
tab = pd.read_csv(TAB, sep="\t")
s = s.merge(tab[["library", "run", "route", "spots"]], on="library", how="left")
assert s["route"].notna().all()
s["suffix"] = s["library"].str.extract(r"(\d+)$")[0].astype(int)
s["log2_mouse_over_ecoli"] = np.log2(s["mouse_pairs_est"] / s["ecoli_pairs_masked"])
s["count_se_log2"] = 1 / (math.log(2) * np.sqrt(s["ecoli_pairs_masked"]))   # Poisson error in E. coli only
s["ecoli_fraction_of_mouse"] = s["ecoli_pairs_masked"] / s["mouse_pairs_est"]
s["total_mouse_depth_est"] = s["spots"] * s["mouse_concordant_rate"]          # whole library, not the 4M head
cols = ["library", "mark", "genotype", "collection_date", "sex", "run", "route", "spots", "trimmed_pairs",
        "mouse_concordant_rate", "mouse_pairs_est", "ecoli_pairs", "ecoli_pairs_masked", "ecoli_unique_masked",
        "ecoli_per_million_input", "ecoli_fraction_of_mouse", "log2_mouse_over_ecoli", "count_se_log2",
        "total_mouse_depth_est"]
s.sort_values(["mark", "collection_date", "genotype", "suffix"])[cols].to_csv(f"{OUT}/per_library_log2.tsv", sep="\t", index=False)

def tci(x, conf=0.95):
    x = np.asarray(x, float); n = len(x)
    if n < 2: return (float("nan"), float("nan"))
    h = stats.t.ppf(0.5 + conf / 2, n - 1) * x.std(ddof=1) / math.sqrt(n)
    return (x.mean() - h, x.mean() + h)

def mde_paired(sd_diff, n, power=0.8, alpha=0.05):
    """Smallest true mean log2 difference detectable with n paired differences of SD sd_diff."""
    df = n - 1
    return (stats.t.ppf(1 - alpha / 2, df) + stats.t.ppf(power, df)) * sd_diff / math.sqrt(n)

rep, dates, pairs, summary = [], [], [], []
for mark, g in s.groupby("mark"):
    y = "log2_mouse_over_ecoli"
    # within-genotype spread, ignoring date
    for gt, h in g.groupby("genotype"):
        rep.append(dict(mark=mark, genotype=gt, n=len(h), mean=h[y].mean(), sd=h[y].std(ddof=1),
                        min=h[y].min(), max=h[y].max(), range=h[y].max() - h[y].min()))
    # residual SD after removing date and genotype (per-reaction scatter relevant to date-paired comparisons)
    X = pd.get_dummies(g[["collection_date", "genotype"]], drop_first=True).astype(float)
    X.insert(0, "icpt", 1.0)
    beta, res, rank, _ = np.linalg.lstsq(X.values, g[y].values, rcond=None)
    resid = g[y].values - X.values @ beta
    df_res = len(g) - rank
    resid_sd = math.sqrt((resid ** 2).sum() / df_res) if df_res > 0 else float("nan")
    # date-level: mean(mut) - mean(ctrl) on each date
    dd = []
    for d, h in g.groupby("collection_date"):
        c = h[h.genotype == "ctrl"][y]; m = h[h.genotype == "mut"][y]
        if len(c) and len(m):
            dd.append(m.mean() - c.mean())
            dates.append(dict(mark=mark, collection_date=d, n_ctrl=len(c), n_mut=len(m), ctrl_mean=c.mean(),
                              mut_mean=m.mean(), diff_log2_mut_minus_ctrl=m.mean() - c.mean(),
                              ratio=2 ** (m.mean() - c.mean())))
    # suffix pairs within date (Ctrl_i with Mut_i; suffixes share dates in this design)
    pp = []
    for i, h in g.groupby("suffix"):
        c = h[h.genotype == "ctrl"]; m = h[h.genotype == "mut"]
        if len(c) == 1 and len(m) == 1:
            assert c.collection_date.iloc[0] == m.collection_date.iloc[0], (mark, i)
            dlt = m[y].iloc[0] - c[y].iloc[0]; pp.append(dlt)
            pairs.append(dict(mark=mark, pair=i, collection_date=c.collection_date.iloc[0],
                              ctrl=c.library.iloc[0], mut=m.library.iloc[0], sex_ctrl=c.sex.iloc[0], sex_mut=m.sex.iloc[0],
                              diff_log2_mut_minus_ctrl=dlt, ratio=2 ** dlt,
                              count_se=math.sqrt(c.count_se_log2.iloc[0] ** 2 + m.count_se_log2.iloc[0] ** 2)))
    dd, pp = np.array(dd), np.array(pp)
    lo, hi = tci(dd); plo, phi = tci(pp)
    summary.append(dict(
        mark=mark, n_libraries=len(g), n_dates=len(dd),
        sd_within_ctrl=g[g.genotype == "ctrl"][y].std(ddof=1), sd_within_mut=g[g.genotype == "mut"][y].std(ddof=1),
        sd_within_pooled=math.sqrt(((g[g.genotype == "ctrl"][y].var(ddof=1) * (sum(g.genotype == "ctrl") - 1)) +
                                    (g[g.genotype == "mut"][y].var(ddof=1) * (sum(g.genotype == "mut") - 1))) / (len(g) - 2)),
        resid_sd_after_date_genotype=resid_sd, resid_df=df_res,
        date_mean_diff_log2=dd.mean(), date_diff_sd=dd.std(ddof=1) if len(dd) > 1 else float("nan"),
        date_diff_ci95_lo=lo, date_diff_ci95_hi=hi, date_mean_ratio=2 ** dd.mean(),
        date_diff_t_p=(stats.ttest_1samp(dd, 0).pvalue if len(dd) > 1 else float("nan")),
        n_suffix_pairs=len(pp), pair_mean_diff_log2=pp.mean(), pair_diff_sd=pp.std(ddof=1),
        pair_ci95_lo=plo, pair_ci95_hi=phi, pair_mean_ratio=2 ** pp.mean(),
        pair_t_p=stats.ttest_1samp(pp, 0).pvalue,
        mde80_log2_suffix_pairs=mde_paired(pp.std(ddof=1), len(pp)),
        mde80_ratio_suffix_pairs=2 ** mde_paired(pp.std(ddof=1), len(pp)),
    ))
pd.DataFrame(rep).to_csv(f"{OUT}/replicate_spread.tsv", sep="\t", index=False)
pd.DataFrame(dates).to_csv(f"{OUT}/date_differences.tsv", sep="\t", index=False)
pd.DataFrame(pairs).to_csv(f"{OUT}/suffix_pairs.tsv", sep="\t", index=False)
summ = pd.DataFrame(summary); summ.to_csv(f"{OUT}/mark_summary.tsv", sep="\t", index=False)

# (4) does the E. coli fraction track total mouse depth or collection date?
pil = pd.read_csv(PILOT, sep="\t")
pil = pil[pil["mark"].isin(["H3K27ac", "H3K27me3"])].copy()
meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t")
pil = pil.merge(meta[["public_name", "spots"]].rename(columns={"public_name": "library"}), on="library")
pil["total_mouse_depth_est"] = pil["spots"] * pil["mouse_concordant_rate"]
pil["log2_mouse_over_ecoli"] = np.log2(pil["mouse_pairs_est"] / pil["ecoli_pairs_masked"])
allx = pd.concat([s.assign(set="ub+me1"), pil.assign(set="pilot ac/me3")], ignore_index=True)
allx["date_num"] = pd.to_datetime(allx["collection_date"]).map(pd.Timestamp.toordinal)
cor = []
for label, d in [("ub+me1 (20)", allx[allx.set == "ub+me1"]), ("all 24", allx),
                 ("ub (12)", allx[allx.mark == "H2AK119ub"]), ("me1 (8)", allx[allx.mark == "H3K27me1"])]:
    lf = np.log2(d["ecoli_pairs_masked"] / d["mouse_pairs_est"])
    r1 = stats.spearmanr(np.log10(d["total_mouse_depth_est"]), lf)
    r2 = stats.spearmanr(d["date_num"], lf)
    # share of variance in log2 E. coli fraction explained by collection date (one-way ANOVA)
    groups = [lf[d.collection_date == k].values for k in sorted(d.collection_date.unique())]
    groups = [x for x in groups if len(x) > 0]
    ss_tot = ((lf - lf.mean()) ** 2).sum()
    ss_b = sum(len(x) * (x.mean() - lf.mean()) ** 2 for x in groups)
    F = stats.f_oneway(*[x for x in groups if len(x) > 1]) if sum(len(x) > 1 for x in groups) > 1 else None
    cor.append(dict(set=label, n=len(d), spearman_depth_rho=r1.statistic, spearman_depth_p=r1.pvalue,
                    spearman_date_rho=r2.statistic, spearman_date_p=r2.pvalue, n_dates=len(groups),
                    date_eta2=ss_b / ss_tot, anova_date_p=(F.pvalue if F is not None else float("nan"))))
    # within mark: does genotype or date explain more?
pd.DataFrame(cor).to_csv(f"{OUT}/fraction_correlations.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
print(s.sort_values(["mark", "collection_date", "genotype", "suffix"])[["library", "collection_date", "sex", "route", "mouse_pairs_est", "ecoli_pairs_masked", "log2_mouse_over_ecoli", "count_se_log2"]].round(4).to_string())
print(pd.DataFrame(rep).round(4).to_string())
print(pd.DataFrame(dates).round(4).to_string())
print(pd.DataFrame(pairs).round(4).to_string())
print(summ.round(4).T.to_string())
print(pd.DataFrame(cor).round(4).to_string())
