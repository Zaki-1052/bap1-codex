# research/investigations/ub_composition/code/map_rna_adjusted.py
"""Map-RNA association after adjusting for local peak density (control H3K27ac peaks, DiffBind ub-up peaks
per Mb), control PC1 and the gene's own promoter/body ub-up overlap. Genes clustered by chromosome."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
G = G[G.in_model & G.log2FoldChange.notna() & G.chrom.isin([f"chr{i}" for i in range(1, 20)])].copy()
G["mb"] = ((G.start + G.end) // 2) // 1_000_000; G["loglen"] = np.log10(G.end - G.start); G["logbm"] = np.log2(G.baseMean + 1)
M = pd.read_csv("specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean().rename("ub_map").reset_index()
def per_mb(path, name):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
    b["mb"] = ((b.s + b.e) // 2) // 1_000_000
    return b.groupby(["chrom", "mb"]).size().rename(name).reset_index()
ac = per_mb("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed", "n_ac")
up = per_mb("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", "n_ubup")
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["chrom", "start", "adult_ctrl", "adult_change"])
pc["mb"] = pc.start // 1_000_000; pc = pc.groupby(["chrom", "mb"])[["adult_ctrl", "adult_change"]].mean().reset_index()
# gene's own overlap with a DiffBind ub-up peak (body +/- 5 kb)
upb = pd.read_csv("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
own = []
for c, g in G.groupby("chrom"):
    u = upb[upb.chrom == c].sort_values("s"); ss, ee = u.s.to_numpy(), u.e.to_numpy()
    lo = np.searchsorted(ee, g.start.to_numpy() - 5000); hi = np.searchsorted(ss, g.end.to_numpy() + 5000)
    own.append(pd.Series(hi - lo, index=g.index))
G["own_ubup"] = pd.concat(own).clip(lower=0)
D = G.merge(ub, on=["chrom", "mb"]).merge(ac, on=["chrom", "mb"], how="left").merge(up, on=["chrom", "mb"], how="left").merge(pc, on=["chrom", "mb"], how="left")
D[["n_ac", "n_ubup"]] = D[["n_ac", "n_ubup"]].fillna(0)
D["own_any"] = (D.own_ubup > 0).astype(int)
rows = []
for f in ["log2FoldChange ~ ub_map + loglen + logbm",
          "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup)",
          "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change",
          "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change + own_any",
          "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change + own_any + C(chrom)"]:
    d = D.dropna(subset=["adult_ctrl"])
    fit = smf.ols(f, d).fit(cov_type="cluster", cov_kwds={"groups": d.chrom})
    rows.append({"model": f.replace("log2FoldChange ~ ", ""), "n": int(fit.nobs), "ub_map_coef": fit.params["ub_map"], "se": fit.bse["ub_map"], "own_any_coef": fit.params.get("own_any", np.nan)})
R = pd.DataFrame(rows); print(R.round(4).to_string(index=False)); R.to_csv("results/map_rna_adjusted.tsv", sep="\t", index=False)
# genes without own ub-up overlap only
d = D.dropna(subset=["adult_ctrl"]); d0 = d[d.own_any == 0]
fit = smf.ols("log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change", d0).fit(cov_type="cluster", cov_kwds={"groups": d0.chrom})
print("genes with no ub-up peak within 5 kb:", int(fit.nobs), "ub_map coef", round(fit.params["ub_map"], 4), "se", round(fit.bse["ub_map"], 4))
