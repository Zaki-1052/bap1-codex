# research/reviews/opus_audit/meth_result5/code/part4_sections68_70.py
"""Part 4. Sections 69 and 70 (methylation change vs MeCP2-GST gene mean fold,
by H3K27me3/H3K27ac gene-body overlap category).

Section 70 drops genes with neither modification significant and computes ONE
Spearman correlation over pooled 5mC and 5hmC "dots" (two dots for genes with
both significant). The two modifications move in opposite directions, so the
pooled coefficient mixes two relationships. This script reproduces the
archived 69/70 coefficients and reports the separate coefficients within the
section 70 selection and in all genes.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import LAB_TABLES, ROOT, STATES, write

db = pd.read_csv(LAB_TABLES / "diffbind_gene_level_all_marks.tsv", sep="\t")
gst = pd.read_csv(ROOT / "repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t",
                  usecols=["SYMBOL", "Fold"])
gst = gst[gst.SYMBOL.notna() & (gst.SYMBOL != "")]
mg = gst.groupby("SYMBOL").Fold.mean().rename("mecp2_mean_fold")
gm = pd.read_csv(STATES / "gene_mc_states_labconv.tsv", sep="\t")[["gene", "chr", "start", "end", "H3K27me3", "H3K27ac"]]
m = db[["gene", "chr", "start", "end", "mc_diff", "hmc_diff", "mc_sig", "hmc_sig"]].merge(
    mg, left_on="gene", right_index=True, how="inner")
m = m[np.isfinite(m.mc_diff) & np.isfinite(m.hmc_diff) & np.isfinite(m.mecp2_mean_fold)]
m = m.merge(gm, on=["gene", "chr", "start", "end"], how="left")
print("genes", len(m), "with overlap flags", m.H3K27me3.notna().sum())
m["cat"] = np.select([m.H3K27me3.astype(bool) & m.H3K27ac.astype(bool), m.H3K27me3.astype(bool),
                      m.H3K27ac.astype(bool)],
                     ["K27me3 + K27ac (Bivalent)", "K27me3 only (Fac. Het)", "K27ac only (Active)"], "Neither")
m["mc_sig"] = m.mc_sig.astype(str).str.upper() == "TRUE"
m["hmc_sig"] = m.hmc_sig.astype(str).str.upper() == "TRUE"
rows = []
for cat, t in m.groupby("cat"):
    sel = t[t.mc_sig | t.hmc_sig]
    dots_x = np.concatenate([sel.loc[sel.mc_sig, "mc_diff"], sel.loc[sel.hmc_sig, "hmc_diff"]])
    dots_y = np.concatenate([sel.loc[sel.mc_sig, "mecp2_mean_fold"], sel.loc[sel.hmc_sig, "mecp2_mean_fold"]])
    rows.append({"mark_category": cat, "n_genes_all": len(t), "n_genes_sec70": len(sel), "n_dots_sec70": len(dots_x),
                 "rho_pooled_dots (sec70 reproduction)": spearmanr(dots_x, dots_y).statistic,
                 "rho_5mC_sig5mC_only": spearmanr(sel.loc[sel.mc_sig, "mc_diff"], sel.loc[sel.mc_sig, "mecp2_mean_fold"]).statistic,
                 "rho_5hmC_sig5hmC_only": spearmanr(sel.loc[sel.hmc_sig, "hmc_diff"], sel.loc[sel.hmc_sig, "mecp2_mean_fold"]).statistic,
                 "rho_5mC_all_genes (sec69)": spearmanr(t.mc_diff, t.mecp2_mean_fold).statistic,
                 "rho_5hmC_all_genes (sec69)": spearmanr(t.hmc_diff, t.mecp2_mean_fold).statistic})
out = pd.DataFrame(rows)
arch70 = pd.read_csv(LAB_TABLES / "70_sig_category_by_mark_stats.tsv", sep="\t")[["mark_category", "n_genes", "n_dots", "spearman_rho"]]
arch69 = pd.read_csv(LAB_TABLES / "69_mc_hmc_mecp2_by_mark_stats.tsv", sep="\t")[["mark_category", "spearman_rho_5mC", "spearman_rho_5hmC"]]
out = out.merge(arch70.rename(columns={"n_genes": "archived70_n_genes", "n_dots": "archived70_n_dots",
                                       "spearman_rho": "archived70_rho"}), on="mark_category", how="left")
out = out.merge(arch69.rename(columns={"spearman_rho_5mC": "archived69_rho_5mC",
                                       "spearman_rho_5hmC": "archived69_rho_5hmC"}), on="mark_category", how="left")
write(out, "p4_sections69_70_correlations.tsv")
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(out.T.to_string())
