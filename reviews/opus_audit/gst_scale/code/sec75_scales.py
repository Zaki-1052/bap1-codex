# research/reviews/opus_audit/gst_scale/code/sec75_scales.py
"""Section 75 numbers on alternative scales, closure test and tipping offsets.

Section 75 gene 'gene-body MeCP2 fold' (mecp2_mean_fold, from section 59) = Conc-weighted mean of DiffBind
peak Fold over all peaks whose ChIPseeker SYMBOL is the gene (Conc > 0). Classes: Has UP peak(s) / Has DOWN
peak(s) only / No significant peaks (FDR < 0.05). Reported medians: +0.224, -0.128, -0.021 (2,052 / 518 /
18,625 genes; sections_74-78_results.md).

1. Reproduce from the lab files (59_quadrant_master.tsv, MeCP2_annotated.txt) on all and autosomal genes.
2. Recompute with unshrunk DESeq2 MLE log2FC from deseq_scales.R under each scale (autosomal windows),
   same Conc weights; classes fixed to the lab's calls and, separately, re-called on each scale.
3. Closure: share s of each library's MAPQ>=30 unique autosomal fragments in the lab UP windows; dilution of
   everything else predicted by log2((1-s_mut)/(1-s_ctrl)) per batch.
4. Tipping offsets: uniform shift c (added to every fold) that sets the NS-class median to 0, and the shift
   that equalises UP and DOWN call counts (Wald z' = (log2FC + c)/lfcSE, BH), approximate (dispersions fixed).
Outputs: results/sec75_scales.tsv, results/sec75_closure.tsv, results/sec75_tipping.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
QM = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables/59_quadrant_master.tsv"
ANN = "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt"
CLASSES = ["Has UP peak(s)", "Has DOWN peak(s) only", "No significant peaks"]

full = pd.read_csv(ANN, sep="\t", quoting=3, low_memory=False)
qm = pd.read_csv(QM, sep="\t", quoting=3)
pk = pd.read_csv(RES / "peak_windows.tsv.gz", sep="\t")  # autosomal windows with peak_id


def gene_table(df, fold_col, status_col):
    d = df[df.SYMBOL.notna() & (df.SYMBOL != "") & np.isfinite(df[fold_col]) & np.isfinite(df.Conc) & (df.Conc > 0)]
    w = d.groupby("SYMBOL").apply(lambda x: np.sum(x[fold_col] * x.Conc) / np.sum(x.Conc), include_groups=False)
    st = df[df.SYMBOL.notna() & (df.SYMBOL != "")].groupby("SYMBOL")[status_col].agg(
        lambda s: CLASSES[0] if (s == "UP").any() else (CLASSES[1] if (s == "DOWN").any() else CLASSES[2]))
    return pd.DataFrame({"fold": w, "cls": st}).dropna()


def summarize(G, genes, label, rows):
    G = G[G.index.isin(genes)]
    for c in CLASSES:
        v = G.fold[G.cls == c]
        rows.append(dict(analysis=label, cls=c, n_genes=len(v), median=float(v.median()), frac_negative=float((v < 0).mean())))
    rows.append(dict(analysis=label, cls="all genes with peaks", n_genes=len(G), median=float(G.fold.median()),
                     frac_negative=float((G.fold < 0).mean())))


rows = []
# 1. lab reproduction
full["status"] = np.where(full.FDR < 0.05, np.where(full.Fold > 0, "UP", "DOWN"), "NS")
Glab = gene_table(full, "Fold", "status")
qm_genes = set(qm.gene[qm.mecp2_mean_fold.notna()])
summarize(Glab, qm_genes, "lab_Fold_all_chrom_qm_genes", rows)
chk = qm.set_index("gene").mecp2_mean_fold.dropna()
common = chk.index.intersection(Glab.index)
print("qm mecp2_mean_fold vs recomputed: n", len(common), "max abs diff", float((chk[common] - Glab.fold[common]).abs().max()), flush=True)
pk["status"] = np.where(pk.FDR < 0.05, np.where(pk.Fold > 0, "UP", "DOWN"), "NS")
Glab_aut = gene_table(pk, "Fold", "status")
aut_genes = set(Glab_aut.index) & qm_genes
summarize(Glab_aut, aut_genes, "lab_Fold_autosomal", rows)
pk["conc_diff"] = pk.Conc_mut - pk.Conc_ctrl
summarize(gene_table(pk, "conc_diff", "status"), aut_genes, "lab_ConcDiff_unshrunk_autosomal", rows)

# 2. scales
runs = sorted(SCR.glob("deseq_fall2025__*.tsv.gz"))
tip = []
for f in runs:
    tag = f.name.removeprefix("deseq_").removesuffix(".tsv.gz")
    r = pd.read_csv(f, sep="\t")
    assert (r.peak_id.values == pk.peak_id.values).all(), tag
    d = pk.copy()
    d["mle"] = r.log2FC.values
    d["own_status"] = np.where(r.padj < 0.05, np.where(r.log2FC > 0, "UP", "DOWN"), "NS")
    summarize(gene_table(d, "mle", "status"), aut_genes, f"{tag}__lab_classes", rows)
    summarize(gene_table(d, "mle", "own_status"), aut_genes, f"{tag}__own_classes", rows)
    # 4. tipping
    G = gene_table(d, "mle", "status"); G = G[G.index.isin(aut_genes)]
    c_med = -float(G.fold[G.cls == CLASSES[2]].median())
    ok = np.isfinite(r.lfcSE) & (r.lfcSE > 0) & np.isfinite(r.log2FC)
    lf, se = r.log2FC[ok].to_numpy(), r.lfcSE[ok].to_numpy()

    def counts(c):
        z = (lf + c) / se
        p = 2 * norm.sf(np.abs(z))
        q = multipletests(p, method="fdr_bh")[1]
        return int(((q < 0.05) & (lf + c > 0)).sum()), int(((q < 0.05) & (lf + c < 0)).sum())
    grid = np.round(np.arange(-0.6, 0.0001, 0.01), 3)
    res = [(c,) + counts(c) for c in grid]
    u0, d0 = counts(0.0)
    eq = next((c for c, u, dn in res[::-1] if u <= dn), np.nan)
    tip.append(dict(run=tag, up_at_0=u0, down_at_0=d0, shift_zeroing_NS_median=c_med, shift_equalising_up_down=eq,
                    up_down_at_minus0p2=counts(-0.2), up_down_at_minus0p3=counts(-0.3)))
S = pd.DataFrame(rows)
S.to_csv(RES / "sec75_scales.tsv", sep="\t", index=False)
T = pd.DataFrame(tip)
T.to_csv(RES / "sec75_tipping.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(S.round(4).to_string())
print(T.to_string())

# 3. closure
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str}).set_index("track")
C = pd.read_parquet(SCR / "peak_counts_q30u.parquet").set_index("peak_id")
up = pk.peak_id[pk.status == "UP"].values
s = C.loc[up].sum(axis=0) / lib.frag_q30u.reindex(C.columns)
allw = C.sum(axis=0) / lib.frag_q30u.reindex(C.columns)
cl = []
for (stage, batch), sub in lib.loc[C.columns].groupby(["stage", "batch"]):
    if set(sub.genotype) != {"ctrl", "mut"}:
        continue
    sc, sm = s[sub.index[sub.genotype == "ctrl"]].mean(), s[sub.index[sub.genotype == "mut"]].mean()
    ac, am = allw[sub.index[sub.genotype == "ctrl"]].mean(), allw[sub.index[sub.genotype == "mut"]].mean()
    cl.append(dict(stage=stage, batch=batch, share_in_lab_UP_ctrl=sc, share_in_lab_UP_mut=sm,
                   log2_UP_share_mut_over_ctrl=np.log2(sm / sc),
                   predicted_dilution_rest=np.log2((1 - sm) / (1 - sc)),
                   share_in_all_windows_ctrl=ac, share_in_all_windows_mut=am,
                   predicted_dilution_outside_windows=np.log2((1 - am) / (1 - ac))))
CL = pd.DataFrame(cl)
CL.to_csv(RES / "sec75_closure.tsv", sep="\t", index=False)
print(CL.round(4).to_string())
