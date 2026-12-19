# research/reviews/opus_audit/meth_result4/verify/code/v1_bed_checks.py
# Independent verifier checks for unit meth_result4 using ONLY the archived
# modality run-5 DMR BEDs and annotation BEDs (no auditor intermediate files).
# Checks: per-context call counts (archived q and autosomal re-BH), three-context
# share, duplicate annotation rows, untested features, shore/shelf overlap with
# called gene bodies (with base rates), information-matched call rates, an
# information + baseline logistic expectation, chrY row coordinates.
import sys, os, datetime
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
import statsmodels.api as sm

print("start", datetime.datetime.utcnow().isoformat(), "UTC", " ".join(sys.argv))
BASE = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality"
RES = f"{BASE}/outputs/run-5/outputs_CG/Results"
OUT = "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
DMR = {  # directories named in _shared_config.R
    "genes": "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
    "shores": "gencode.vM25.mouse.cpg_shores.annotation/DMR_20260402_191531",
    "shelves": "gencode.vM25.mouse.cpg_shelves.annotation/DMR_20260402_191227",
    "promoters": "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045",
    "islands": "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006",
    "tss": "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302",
}
ANN = {"genes": "genes", "shores": "cpg_shores", "shelves": "cpg_shelves",
       "promoters": "promoters", "islands": "cpg_islands", "tss": "tss_region"}
AUTO = [str(i) for i in range(1, 20)]


def load(ctx, mark):
    d = DMR[ctx]
    stamp = d.split("DMR_")[1]
    f = f"{RES}/{d}/DMR_{mark}_control__mutant_{stamp}.bed"
    df = pd.read_csv(f, sep="\t", dtype={"Chromosome": str})
    df["chrom"] = df["Chromosome"].astype(str)
    df["auto"] = df["chrom"].isin(AUTO)
    df["sig_all"] = df["dmr_qvalue"] < 0.05
    q = np.full(len(df), np.nan)
    a = df["auto"].values
    q[a] = multipletests(df.loc[a, "dmr_pvalue"].values, method="fdr_bh")[1]
    df["q_auto"] = q
    df["sig_auto"] = df["q_auto"] < 0.05
    df["info"] = df["num_contexts"] * df["mean_coverage"]
    return df


rows = []
D = {}
for ctx in DMR:
    for mark in ["mc", "hmc"]:
        df = load(ctx, mark)
        D[(ctx, mark)] = df
        ann = pd.read_csv(f"{BASE}/mm10/gencode.vM25.mouse.{ANN[ctx]}.annotation.bed.gz",
                          sep="\t", dtype={"Chromosome": str})
        ann_auto = ann[ann["Chromosome"].isin(AUTO)]
        dup_ann = int(ann.duplicated(["Chromosome", "Start", "End"]).sum())
        r = dict(context=ctx, mark=mark, rows_all=len(df), rows_auto=int(df.auto.sum()),
                 rows_X=int((df.chrom == "X").sum()), rows_Y=int((df.chrom == "Y").sum()),
                 sig_all_q=int(df.sig_all.sum()), sig_auto_reBH=int(df.sig_auto.sum()),
                 frac_auto=round(100 * df.sig_auto.sum() / df.auto.sum(), 2),
                 sig_X=int((df.sig_all & (df.chrom == "X")).sum()),
                 sig_Y=int((df.sig_all & (df.chrom == "Y")).sum()),
                 annotated_auto=len(ann_auto),
                 annotated_auto_unique=int((~ann_auto.duplicated(["Chromosome", "Start", "End"])).sum()),
                 untested_auto=len(ann_auto) - int(df.auto.sum()),
                 dup_coord_rows_annotation=dup_ann,
                 dup_coord_rows_dmr=int(df.duplicated(["Chromosome", "Start", "End"]).sum()),
                 sig_auto_in_dup_extra=int(df[df.auto & df.duplicated(["Chromosome", "Start", "End"])].sig_auto.sum()),
                 sum_num_contexts_auto=int(df.loc[df.auto, "num_contexts"].sum()))
        if ctx == "genes":
            dd = df.sort_values("dmr_qvalue").drop_duplicates("Name")
            r["genes_dedup_rows"] = len(dd)
            r["genes_dedup_sig"] = int(dd.sig_all.sum())
        rows.append(r)
summ = pd.DataFrame(rows)
summ.to_csv(f"{OUT}/v1_context_counts.tsv", sep="\t", index=False)
print(summ.to_string())

# three-context share
for mark in ["mc", "hmc"]:
    tot_all = sum(D[(c, mark)].sig_all.sum() for c in DMR)
    three_all = sum(D[(c, mark)].sig_all.sum() for c in ["genes", "shores", "shelves"])
    tot_a = sum(D[(c, mark)].sig_auto.sum() for c in DMR)
    three_a = sum(D[(c, mark)].sig_auto.sum() for c in ["genes", "shores", "shelves"])
    print(f"three-context share {mark}: all-chrom archived q {three_all}/{tot_all} = {100*three_all/tot_all:.1f}%;"
          f" autosomal reBH {three_a}/{tot_a} = {100*three_a/tot_a:.1f}%")


# ---- overlap of shore/shelf calls with gene bodies -------------------------
def overlap_gene(small, genes):
    """For each small-feature row, flags: overlaps any tested gene; overlaps a
    called gene with same sign; overlaps any called gene; contained in a gene."""
    out = {k: np.zeros(len(small), bool) for k in ["any", "same", "called_any", "contained", "uncalled_only"]}
    for ch in AUTO:
        s = small[small.chrom == ch]
        g = genes[genes.chrom == ch].sort_values("Start")
        if len(s) == 0 or len(g) == 0:
            continue
        gs, ge = g.Start.values, g.End.values
        gsig, gdir = g.sig_auto.values, np.sign(g.mod_difference.values)
        maxlen = (ge - gs).max()
        for i, (idx, row) in enumerate(s.iterrows()):
            lo = np.searchsorted(gs, row.Start - maxlen, "left")
            hi = np.searchsorted(gs, row.End, "left")
            cand = np.arange(lo, hi)
            ov = cand[(gs[cand] < row.End) & (ge[cand] > row.Start)]
            pos = small.index.get_loc(idx)
            if len(ov):
                out["any"][pos] = True
                out["contained"][pos] = bool(((gs[ov] <= row.Start) & (ge[ov] >= row.End)).any())
                out["called_any"][pos] = bool(gsig[ov].any())
                out["same"][pos] = bool((gsig[ov] & (gdir[ov] == np.sign(row.mod_difference))).any())
                out["uncalled_only"][pos] = not bool(gsig[ov].any())
    return out


ovrows = []
for mark in ["mc", "hmc"]:
    genes = D[("genes", mark)]
    genes = genes[genes.auto]
    for ctx in ["shores", "shelves"]:
        s = D[(ctx, mark)]
        s = s[s.auto].reset_index(drop=True)
        o = overlap_gene(s, genes)
        sig = s.sig_auto.values
        r = dict(mark=mark, context=ctx, tested=len(s), called=int(sig.sum()),
                 tested_overlap_gene_pct=round(100 * o["any"].mean(), 1),
                 called_overlap_gene_pct=round(100 * o["any"][sig].mean(), 1),
                 called_contained_gene_pct=round(100 * o["contained"][sig].mean(), 1),
                 called_in_samedir_called_gene_pct=round(100 * o["same"][sig].mean(), 1),
                 # base rates: call rate of shore by gene status
                 callrate_in_called_gene=round(100 * sig[o["called_any"]].mean(), 1),
                 n_in_called_gene=int(o["called_any"].sum()),
                 callrate_in_uncalled_gene_only=round(100 * sig[o["uncalled_only"]].mean(), 1),
                 n_in_uncalled_gene_only=int(o["uncalled_only"].sum()),
                 callrate_outside_genes=round(100 * sig[~o["any"]].mean(), 1),
                 n_outside_genes=int((~o["any"]).sum()))
        # same-direction concordance among called shores inside called genes
        ovrows.append(r)
ov = pd.DataFrame(ovrows)
ov.to_csv(f"{OUT}/v1_overlap.tsv", sep="\t", index=False)
print(ov.to_string())

# ---- information deciles (lab calls, 5mC) ----------------------------------
allf = []
for ctx in DMR:
    df = D[(ctx, "mc")]
    df = df[df.auto].copy()
    df["context"] = ctx
    allf.append(df[["context", "info", "mean_mod_group_1", "sig_auto"]])
allf = pd.concat(allf, ignore_index=True)
allf["dec"] = pd.qcut(np.log10(allf["info"]), 10, labels=False) + 1
tab = allf.groupby(["dec", "context"]).sig_auto.agg(["size", "mean"]).reset_index()
tab["mean"] = (100 * tab["mean"]).round(1)
tab.to_csv(f"{OUT}/v1_info_deciles_lab_mc.tsv", sep="\t", index=False)
print(tab[tab.context.isin(["genes", "shores", "shelves"])].pivot(index="dec", columns="context", values=["size", "mean"]).to_string())
top = allf[allf.dec == 10].context.value_counts()
print("decile 10 composition:", top.to_dict(), " genes total", int((allf.context == "genes").sum()))

# ---- logistic expectation (no context term) --------------------------------
allf["y"] = allf.sig_auto.astype(int)
allf["linfo"] = np.log10(allf["info"])
allf["ctrl"] = allf["mean_mod_group_1"]
m = smf.glm("y ~ bs(linfo, df=5) + bs(ctrl, df=5)", data=allf, family=sm.families.Binomial()).fit()
allf["p"] = m.predict(allf)
oe = allf.groupby("context").agg(obs=("y", "sum"), exp=("p", "sum"))
oe["ratio"] = (oe.obs / oe.exp).round(2)
oe.to_csv(f"{OUT}/v1_obs_exp_lab_mc.tsv", sep="\t")
print(oe.to_string())
# sensitivity: info only
m2 = smf.glm("y ~ bs(linfo, df=5)", data=allf, family=sm.families.Binomial()).fit()
allf["p2"] = m2.predict(allf)
oe2 = allf.groupby("context").agg(obs=("y", "sum"), exp=("p2", "sum"))
oe2["ratio"] = (oe2.obs / oe2.exp).round(2)
print("info-only expectation:\n", oe2.to_string())
oe2.to_csv(f"{OUT}/v1_obs_exp_lab_mc_infoonly.tsv", sep="\t")

# ---- chrY rows ---------------------------------------------------------------
yrows = []
for (ctx, mark), df in D.items():
    y = df[df.chrom == "Y"]
    for _, r in y.iterrows():
        yrows.append(dict(context=ctx, mark=mark, start=r.Start, end=r.End, name=r.get("Name", ""),
                          q=r.dmr_qvalue, cov=r.mean_coverage, n=r.num_contexts,
                          in_PAR=bool(r.Start >= 90745845)))
yr = pd.DataFrame(yrows)
yr.to_csv(f"{OUT}/v1_chrY_rows.tsv", sep="\t", index=False)
print(yr.to_string())
print("end", datetime.datetime.utcnow().isoformat(), "UTC")
