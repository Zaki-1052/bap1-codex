# research/investigations/ub_composition/code/map_rna.py
"""Do genes in megabases that gain or lose quiet-chromatin H2AK119ub share change nuclear RNA?
Adult gene-level DESeq2 results (Astra's salmon, sex/age adjusted) joined to the 1 Mb ub map by gene midpoint."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
G = G[G.in_model & G.log2FoldChange.notna() & G.chrom.isin([f"chr{i}" for i in range(1, 20)])].copy()
G["mb"] = ((G.start + G.end) // 2) // 1_000_000
G["len"] = G.end - G.start
M = pd.read_csv("specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean().rename("ub_map").reset_index()
D = G.merge(ub, on=["chrom", "mb"], how="inner")
print("genes with map:", len(D))
print("Spearman gene log2FC vs megabase ub map:", round(spearmanr(D.log2FoldChange, D.ub_map)[0], 3))
# within expression and length strata
D["expr_q"] = pd.qcut(np.log2(D.baseMean + 1), 4, labels=False); D["len_q"] = pd.qcut(np.log10(D.len), 4, labels=False)
for k in ["expr_q", "len_q"]:
    print(k, D.groupby(k).apply(lambda g: round(spearmanr(g.log2FoldChange, g.ub_map)[0], 3), include_groups=False).to_dict())
D["map_q"] = pd.qcut(D.ub_map, 5, labels=False)
S = D.groupby("map_q").agg(n=("log2FoldChange", "size"), mean_lfc=("log2FoldChange", "mean"), frac_down_sig=("padj", lambda p: float(((p < 0.05)).mean())), median_len_kb=("len", lambda x: float(np.median(x) / 1e3)), map=("ub_map", "mean"))
D2 = D.assign(sig=D.padj < 0.05)
S["frac_down"] = D2.groupby("map_q").apply(lambda g: float(((g.padj < 0.05) & (g.log2FoldChange < 0)).mean()), include_groups=False)
S["frac_up"] = D2.groupby("map_q").apply(lambda g: float(((g.padj < 0.05) & (g.log2FoldChange > 0)).mean()), include_groups=False)
print(S.round(3).to_string())
import statsmodels.formula.api as smf
D["loglen"] = np.log10(D.len); D["logbm"] = np.log2(D.baseMean + 1)
fit = smf.ols("log2FoldChange ~ ub_map + loglen + logbm", D).fit(cov_type="cluster", cov_kwds={"groups": D.chrom})
print(fit.summary().tables[1])
S.to_csv("results/map_rna_quintiles.tsv", sep="\t")
