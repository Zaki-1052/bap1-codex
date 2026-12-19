# research/reviews/opus_audit/meth_result4/code/analysis.py
"""Context summaries, information/power comparison, overlap, orthogonal contrasts,
exact relabeling over the 35 balanced partitions, and PCA checks for Methylation Result 4.

Inputs: results/counts_<context>.tsv.gz (counts.py), results/pool_models.tsv.gz (models.R),
the archived run-5 annotation BEDs and the lab's gene-body regional-fraction extract used by
section_85_qc_pca_sex.R. Outputs: results/*.tsv and figures/*.pdf/png. All numbers in the
README come from these tables; see logs/analysis.log.
"""
import itertools, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results"
FIG = HERE / "figures"; FIG.mkdir(exist_ok=True)
CTX = ["genes", "shores", "shelves", "promoters", "cgi", "tss"]
LABEL = {"genes": "Gene bodies", "shores": "CpG shores", "shelves": "CpG shelves", "promoters": "Promoters",
         "cgi": "CpG islands", "tss": "TSS regions"}
ANNOT = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10")
ANNOT_FILE = {"genes": "genes", "promoters": "promoters", "tss": "tss_region", "cgi": "cpg_islands",
              "shores": "cpg_shores", "shelves": "cpg_shelves"}
EXTRACT = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/"
               "gencode.vM25.mouse.genes.annotation/Extract_20260402_190326")
META = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
IDS = ['evoC-Bap1-ctrl-F', 'evoC-Bap1-ctrl-F-B2', 'evoC-Bap1-ctrl-M', 'evoC-Bap1-ctrl-M-B2',
       'evoC-Bap1-mut-F', 'evoC-Bap1-mut-F-B2', 'evoC-Bap1-mut-M', 'evoC-Bap1-mut-M-B2']
AUTO = [str(i) for i in range(1, 20)]
CRE = ("8", 30_000_000, 43_000_000)  # tads/cre_artifact_blacklist.bed haplotype block


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def write(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")
    log("wrote", name, len(df))


meta = pd.read_csv(META, sep="\t").set_index("sample_id").loc[IDS]
G = np.where(meta.condition.eq("mutant"), 1, -1)
S = np.where(meta.sex.eq("male"), 1, -1)
B = np.where(meta.batch.eq(2), 1, -1)
ORTH = {"G": G, "S": S, "B": B, "GxS": G * S, "GxB": G * B, "BxS": B * S, "GxBxS": G * B * S}
NULLS = ["GxS", "GxB", "BxS", "GxBxS"]
assert np.allclose(np.array(list(ORTH.values())) @ np.array(list(ORTH.values())).T, 8 * np.eye(7))


def load(ctx):
    t = pd.read_csv(RES / f"counts_{ctx}.tsv.gz", sep="\t", dtype={"Chromosome": str})
    t["cls"] = np.where(t.Chromosome.isin(AUTO), "auto", t.Chromosome)
    n = t[[f"{s}|n" for s in IDS]].to_numpy(float)
    fr = {m: np.divide(t[[f"{s}|{m}" for s in IDS]].to_numpy(float), n, out=np.full(n.shape, np.nan), where=n > 0)
          for m in ["mc", "hmc", "modc"]}
    return t, n, fr


def contrast(x, v):
    """mean(+1 pools) - mean(-1 pools), percentage points; x is features x 8 fractions."""
    return 100 * (x[:, v > 0].mean(axis=1) - x[:, v < 0].mean(axis=1))


# ---------------------------------------------------------------- per-context summary
pm = pd.read_csv(RES / "pool_models.tsv.gz", sep="\t")
rows, contr_rows, info_rows, per_feature = [], [], [], []
for ctx in CTX:
    t, n, fr = load(ctx)
    ann = pd.read_csv(ANNOT / f"gencode.vM25.mouse.{ANNOT_FILE[ctx]}.annotation.bed.gz", sep="\t", dtype={"Chromosome": str})
    a = t.cls.eq("auto").to_numpy()
    qa = np.full(len(t), np.nan)
    for m in ["mc", "hmc"]:
        # Lab binomial model: archived q (family = all tested rows, all chromosomes) and BH redone on autosomes only.
        t[f"{m}_qauto"] = np.nan
        t.loc[a, f"{m}_qauto"] = sm.stats.multipletests(t.loc[a, f"{m}_p"], method="fdr_bh")[1]
    r = dict(context=ctx, annotated=len(ann), annotated_auto=int(ann.Chromosome.isin(AUTO).sum()),
             tested=len(t), tested_auto=int(a.sum()), tested_X=int(t.cls.eq("X").sum()), tested_Y=int(t.cls.eq("Y").sum()),
             cpgs_auto=int(t.loc[a, "num_contexts"].sum()), median_cpgs=float(t.loc[a, "num_contexts"].median()),
             median_width_bp=float((t.End - t.Start)[a].median()), median_cpg_depth=float(t.loc[a, "mean_coverage"].median()),
             median_calls_per_feature=float(np.median(n[a].sum(axis=1))),
             ctrl_mc_pct=float(np.median(100 * fr["mc"][a][:, G < 0].mean(axis=1))),
             ctrl_hmc_pct=float(np.median(100 * fr["hmc"][a][:, G < 0].mean(axis=1))))
    if ctx == "genes":
        # Figure 03a counts gene rows after dedup_by_gene (lowest q per Name), all chromosomes.
        dd = t.sort_values("mc_q").drop_duplicates("name")
        r["lab_fig03a_mc_dedup_n"] = len(dd); r["lab_fig03a_mc_dedup_sig"] = int((dd.mc_q < .05).sum())
    for m in ["mc", "hmc"]:
        sig_all = t[f"{m}_q"] < .05
        r[f"lab_{m}_sig_allchrom"] = int(sig_all.sum()); r[f"lab_{m}_pct_allchrom"] = 100 * sig_all.mean()
        r[f"lab_{m}_sig_X"] = int((sig_all & t.cls.eq("X")).sum()); r[f"lab_{m}_sig_Y"] = int((sig_all & t.cls.eq("Y")).sum())
        sa = t.loc[a, f"{m}_qauto"] < .05
        r[f"lab_{m}_sig_auto"] = int(sa.sum()); r[f"lab_{m}_pct_auto"] = 100 * sa.mean()
        r[f"lab_{m}_up_auto"] = int((sa & (t.loc[a, f"{m}_delta"] > 0)).sum())
        for meth in ["edgeR", "asin"]:
            z = pm[(pm.context == ctx) & (pm.chrom_class == "auto") & (pm.mark == m) & (pm.method == meth)]
            assert len(z) == a.sum()
            s = z.q < .05
            r[f"{meth}_{m}_sig_auto"] = int(s.sum()); r[f"{meth}_{m}_pct_auto"] = 100 * s.mean()
            r[f"{meth}_{m}_up_auto"] = int((s & (z.beta > 0)).sum())
        # Effect sizes against pool noise: G contrast vs the four interaction contrasts (same variance under exchangeable noise).
        x = fr[m][a]
        cg = contrast(x, G)
        nulls = np.stack([contrast(x, ORTH[k]) for k in NULLS])
        for thr in [1, 2, 5]:
            r[f"{m}_absdelta_ge{thr}_pct"] = 100 * np.mean(np.abs(cg) >= thr)
            r[f"{m}_null_ge{thr}_pct"] = 100 * np.mean(np.abs(nulls) >= thr)
        r[f"{m}_median_absdelta_pp"] = float(np.median(np.abs(cg)))
        r[f"{m}_median_absnull_pp"] = float(np.median(np.abs(nulls)))
        # Information: binomial SE vs pool SE (limma percent model, same design as the genotype test).
        nc, nm = n[a][:, G < 0].sum(axis=1), n[a][:, G > 0].sum(axis=1)
        k = t.loc[a, [f"{s}|{m}" for s in IDS]].to_numpy(float).sum(axis=1)
        p = k / n[a].sum(axis=1)
        se_bin = 100 * np.sqrt(p * (1 - p) * (1 / nc + 1 / nm))
        z = pm[(pm.context == ctx) & (pm.chrom_class == "auto") & (pm.mark == m) & (pm.method == "percent")].set_index("row").loc[t.loc[a, "row"].to_numpy()]
        assert np.allclose(z.delta_pp.to_numpy(), cg, atol=1e-4)  # pool_models.tsv.gz stores 6 significant digits
        se_pool = np.sqrt(z.s2post.to_numpy()) * np.sqrt(0.5)
        df = z.df.to_numpy()
        ratio = se_pool / se_bin
        mde_bin = (stats.norm.isf(.0005) + stats.norm.isf(.2)) * se_bin
        mde_pool = (stats.t.isf(.0005, df) + stats.t.isf(.2, df)) * se_pool
        r[f"{m}_median_se_binom_pp"] = float(np.nanmedian(se_bin)); r[f"{m}_median_se_pool_pp"] = float(np.nanmedian(se_pool))
        r[f"{m}_median_se_ratio"] = float(np.nanmedian(ratio[np.isfinite(ratio)]))
        r[f"{m}_median_mde_binom_pp_a001"] = float(np.nanmedian(mde_bin)); r[f"{m}_median_mde_pool_pp_a001"] = float(np.nanmedian(mde_pool))
        pf = pd.DataFrame(dict(context=ctx, mark=m, row=t.loc[a, "row"].to_numpy(), logN=np.log10(n[a].sum(axis=1)),
                               sites=t.loc[a, "num_contexts"].to_numpy(), width=(t.End - t.Start)[a].to_numpy(),
                               ctrl=100 * x[:, G < 0].mean(axis=1), delta=cg, se_bin=se_bin, se_pool=se_pool,
                               lab_call=(t.loc[a, f"{m}_qauto"] < .05).to_numpy().astype(int),
                               pool_call=(pm[(pm.context == ctx) & (pm.chrom_class == "auto") & (pm.mark == m) & (pm.method == "asin")]
                                          .set_index("row").loc[t.loc[a, "row"].to_numpy(), "q"] < .05).to_numpy().astype(int),
                               chrom=t.loc[a, "Chromosome"].to_numpy(), start=t.loc[a, "Start"].to_numpy(), end=t.loc[a, "End"].to_numpy()))
        per_feature.append(pf)
        # Cre-linked haplotype block on chr8 (genotype-linked background): call rate inside vs outside.
        inb = (t.Chromosome.eq(CRE[0]) & (t.End > CRE[1]) & (t.Start < CRE[2]))[a].to_numpy()
        r[f"{m}_cre_block_n"] = int(inb.sum())
        r[f"{m}_cre_block_lab_pct"] = 100 * pf.lab_call[inb].mean() if inb.any() else np.nan
        r[f"{m}_cre_block_pool_pct"] = 100 * pf.pool_call[inb].mean() if inb.any() else np.nan
        r[f"{m}_outside_pool_pct"] = 100 * pf.pool_call[~inb].mean()
    # Orthogonal-contrast summaries for autosomes and chrX (sex question uses these too).
    for cls in ["auto", "X"]:
        sel = t.cls.eq(cls).to_numpy()
        for m in ["mc", "hmc", "modc"]:
            x = fr[m][sel]
            ok = np.isfinite(x).all(axis=1)
            for kname, v in ORTH.items():
                c = contrast(x[ok], v)
                contr_rows.append(dict(context=ctx, cls=cls, mark=m, contrast=kname, n=int(ok.sum()),
                                       mean_pp=c.mean(), rms_pp=np.sqrt(np.mean(c ** 2)),
                                       median_abs_pp=np.median(np.abs(c)), ge1_pct=100 * np.mean(np.abs(c) >= 1),
                                       ge2_pct=100 * np.mean(np.abs(c) >= 2), ge5_pct=100 * np.mean(np.abs(c) >= 5)))
    rows.append(r)

summ = pd.DataFrame(rows)
write(summ, "context_summary.tsv")
write(pd.DataFrame(contr_rows), "orthogonal_contrasts.tsv")
pfa = pd.concat(per_feature, ignore_index=True)
pfa.to_csv(RES / "per_feature.tsv.gz", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- information-adjusted expected calls
oe = []
for m in ["mc", "hmc"]:
    d = pfa[pfa.mark.eq(m)].copy()
    d["ctrl_c"] = d.ctrl.clip(0.5, 99.5)
    for outcome in ["lab_call", "pool_call"]:
        # Pooled over contexts; no context term. Expected = sum of fitted probabilities per context.
        for spec, f in [("info", f"{outcome} ~ bs(logN, df=5)"),
                        ("info+baseline", f"{outcome} ~ bs(logN, df=5) + bs(ctrl_c, df=5)")]:
            fit = smf.glm(f, data=d, family=sm.families.Binomial()).fit()
            d["fit"] = fit.predict(d)
            for ctx, g in d.groupby("context"):
                oe.append(dict(mark=m, outcome=outcome, model=spec, context=ctx, n=len(g), observed=int(g[outcome].sum()),
                               expected=float(g.fit.sum()), o_over_e=float(g[outcome].sum() / g.fit.sum())))
oe = pd.DataFrame(oe)
write(oe, "observed_expected.tsv")

# Stratified view: call rate by context within pooled deciles of log10 total calls.
strat = []
for m in ["mc", "hmc"]:
    d = pfa[pfa.mark.eq(m)].copy()
    d["bin"] = pd.qcut(d.logN, 10, labels=False)
    for (b, ctx), g in d.groupby(["bin", "context"]):
        strat.append(dict(mark=m, decile=int(b), context=ctx, n=len(g), logN_median=g.logN.median(),
                          lab_pct=100 * g.lab_call.mean(), pool_pct=100 * g.pool_call.mean(),
                          absdelta_median=g.delta.abs().median()))
write(pd.DataFrame(strat), "stratified_by_information.tsv")

# ---------------------------------------------------------------- overlap between contexts
def merge(iv):
    iv = iv.sort_values(["chrom", "start"])
    out = []
    for c, g in iv.groupby("chrom", sort=False):
        s, e = g.start.to_numpy(), g.end.to_numpy()
        cur_s, cur_e = s[0], e[0]
        for a_, b_ in zip(s[1:], e[1:]):
            if a_ <= cur_e:
                cur_e = max(cur_e, b_)
            else:
                out.append((c, cur_s, cur_e)); cur_s, cur_e = a_, b_
        out.append((c, cur_s, cur_e))
    return pd.DataFrame(out, columns=["chrom", "start", "end"])


def overlaps_any(q, ref):
    res = np.zeros(len(q), bool)
    for c, g in q.groupby("chrom"):
        r = ref[ref.chrom.eq(c)]
        if len(r) == 0:
            continue
        rs, re_ = r.start.to_numpy(), r.end.to_numpy()
        i = np.searchsorted(rs, g.end.to_numpy(), side="left")  # refs starting before query end
        prev_end = np.concatenate([[-1], np.maximum.accumulate(re_)])[i]
        res[g.index.to_numpy()] = prev_end > g.start.to_numpy()
    return res


ov = []
genes_all = merge(pfa[pfa.context.eq("genes") & pfa.mark.eq("mc")][["chrom", "start", "end"]])
for m in ["mc", "hmc"]:
    gsig = pfa[pfa.context.eq("genes") & pfa.mark.eq(m)]
    gup = merge(gsig[(gsig.lab_call == 1) & (gsig.delta > 0)][["chrom", "start", "end"]])
    gdn = merge(gsig[(gsig.lab_call == 1) & (gsig.delta < 0)][["chrom", "start", "end"]])
    gup_p = merge(gsig[(gsig.pool_call == 1) & (gsig.delta > 0)][["chrom", "start", "end"]])
    gdn_p = merge(gsig[(gsig.pool_call == 1) & (gsig.delta < 0)][["chrom", "start", "end"]])
    for ctx in CTX:
        d = pfa[pfa.context.eq(ctx) & pfa.mark.eq(m)].reset_index(drop=True)
        in_gene = overlaps_any(d[["chrom", "start", "end"]], genes_all)
        lab = d.lab_call.eq(1); pool = d.pool_call.eq(1)
        same_lab = np.where(d.delta > 0, overlaps_any(d[["chrom", "start", "end"]], gup), overlaps_any(d[["chrom", "start", "end"]], gdn))
        same_pool = np.where(d.delta > 0, overlaps_any(d[["chrom", "start", "end"]], gup_p), overlaps_any(d[["chrom", "start", "end"]], gdn_p))
        ov.append(dict(mark=m, context=ctx, n=len(d), overlaps_tested_gene_pct=100 * in_gene.mean(),
                       lab_calls=int(lab.sum()), lab_calls_in_gene_pct=100 * in_gene[lab].mean(),
                       lab_calls_in_samedir_called_gene_pct=100 * same_lab[lab].mean(),
                       pool_calls=int(pool.sum()), pool_calls_in_samedir_called_gene_pct=100 * same_pool[pool].mean() if pool.any() else np.nan))
write(pd.DataFrame(ov), "context_overlap.tsv")

# ---------------------------------------------------------------- exact relabeling over 35 balanced partitions
parts = []
for combo in itertools.combinations(range(8), 4):
    if 0 not in combo:
        continue  # each split counted once (pool 0 always on the + side)
    v = -np.ones(8, int); v[list(combo)] = 1
    parts.append(v)
assert len(parts) == 35
names = {}
for k, v in ORTH.items():
    for i, p in enumerate(parts):
        if np.array_equal(p, v) or np.array_equal(p, -v):
            names[i] = k
assert len(names) == 7
relab = []
for ctx in CTX:
    t, n, fr = load(ctx)
    for cls in ["auto", "X"]:
        sel = t.cls.eq(cls).to_numpy()
        for m in ["mc", "hmc"]:
            x = fr[m][sel]; x = x[np.isfinite(x).all(axis=1)]
            for centered in [False, True]:
                y = x - np.median(x, axis=0) + np.median(x) if centered else x
                stat = np.array([np.mean(contrast(y, p) ** 2) for p in parts])
                cnt2 = np.array([np.mean(np.abs(contrast(y, p)) >= 2) for p in parts])
                order = (-stat).argsort().argsort() + 1
                order2 = (-cnt2).argsort().argsort() + 1
                for i in range(35):
                    relab.append(dict(context=ctx, cls=cls, mark=m, pool_offset_removed=centered, partition=i,
                                      label=names.get(i, ""), plus_pools=",".join(IDS[j].replace("evoC-Bap1-", "") for j in np.flatnonzero(parts[i] > 0)),
                                      ms_pp2=stat[i], rank_ms=int(order[i]), ge2_pct=100 * cnt2[i], rank_ge2=int(order2[i])))
relab = pd.DataFrame(relab)
write(relab, "relabeling_35.tsv")

# ---------------------------------------------------------------- PCA: replicate section 85 and decompose
def lab_pca(mat):
    mat = mat.copy()
    for i in range(len(mat)):
        na = np.isnan(mat[i])
        if na.any() and not na.all():
            mat[i, na] = np.nanmean(mat[i])
    v = np.nanvar(mat, axis=1, ddof=1)
    mat = mat[np.isfinite(v) & (v > 1e-10)]
    X = mat.T
    X = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
    U, s, Vt = np.linalg.svd(X, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2)
    return U * s, var, Vt, mat.shape[0]


pca_rows = []
for m in ["mc", "hmc"]:
    e = pd.read_csv(EXTRACT / f"Extract_{m}_regional-frac_20260402_190326.tsv.gz", sep="\t", dtype={"Chromosome": str})
    cols = [f"{s}_num_{m}_region_frac" for s in IDS]
    for subset, sel in [("all (lab section 85)", np.ones(len(e), bool)), ("autosomes", e.Chromosome.isin(AUTO).to_numpy()),
                        ("chrX only", e.Chromosome.eq("X").to_numpy()), ("chrY only", e.Chromosome.eq("Y").to_numpy()),
                        ("all but chrY", ~e.Chromosome.eq("Y").to_numpy()), ("all but chrX", ~e.Chromosome.eq("X").to_numpy())]:
        mat = e.loc[sel, cols].to_numpy(float)
        sc, var, Vt, nf = lab_pca(mat)
        for pc in range(3):
            row = dict(mark=m, subset=subset, features=nf, n_rows=int(sel.sum()), pc=pc + 1, var_pct=100 * var[pc])
            for k, v in ORTH.items():
                row["r_" + k] = float(np.corrcoef(sc[:, pc], v)[0, 1])
            row["scores"] = ";".join(f"{IDS[j].replace('evoC-Bap1-', '')}:{sc[j, pc]:.1f}" for j in range(8))
            pca_rows.append(row)
    # Share of PC2 squared loadings carried by chrX / chrY features in the lab PCA.
    mat = e[cols].to_numpy(float); chrom = e.Chromosome.to_numpy()
    keep_na = mat.copy()
    for i in range(len(keep_na)):
        na = np.isnan(keep_na[i])
        if na.any() and not na.all():
            keep_na[i, na] = np.nanmean(keep_na[i])
    v = np.nanvar(keep_na, axis=1, ddof=1); okv = np.isfinite(v) & (v > 1e-10)
    sc, var, Vt, nf = lab_pca(mat)
    ch = chrom[okv]
    for pc in range(2):
        w = Vt[pc] ** 2
        pca_rows.append(dict(mark=m, subset="loading share", features=nf, pc=pc + 1,
                             var_pct=np.nan, scores=f"chrX {100 * w[ch == 'X'].sum():.1f}% of loading^2 ({(ch == 'X').sum()} features); "
                                                    f"chrY {100 * w[ch == 'Y'].sum():.1f}% ({(ch == 'Y').sum()} features)"))
    # NA pattern of chrY rows by sex (how the lab imputation treats them)
    y = e.loc[e.Chromosome.eq("Y"), cols]
    pca_rows.append(dict(mark=m, subset="chrY NA pattern", features=len(y), pc=0, var_pct=np.nan,
                         scores="; ".join(f"{IDS[j].replace('evoC-Bap1-', '')}: {int(y.iloc[:, j].notna().sum())} non-NA, median {y.iloc[:, j].median():.3f}" for j in range(8))))
write(pd.DataFrame(pca_rows), "pca_checks.tsv")

# Exact-count PCA per context on autosomes (no imputation needed; all pools covered).
pc2 = []
for ctx in CTX:
    t, n, fr = load(ctx)
    for cls in ["auto", "X"]:
        sel = t.cls.eq(cls).to_numpy()
        for m in ["mc", "hmc"]:
            x = fr[m][sel]; x = x[np.isfinite(x).all(axis=1)]
            sc, var, Vt, nf = lab_pca(x)
            for pc in range(3):
                row = dict(context=ctx, cls=cls, mark=m, features=nf, pc=pc + 1, var_pct=100 * var[pc])
                for k, v in ORTH.items():
                    row["r_" + k] = float(np.corrcoef(sc[:, pc], v)[0, 1])
                pc2.append(row)
write(pd.DataFrame(pc2), "pca_exact_by_context.tsv")
log("done")
