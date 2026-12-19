# research/investigations/ub_composition/code/map_intergenic_rna_own.py
"""RNA slope on the intergenic-only and gene-body-only 1 Mb ub maps, with the full covariate set
including the gene's own DiffBind ub-up overlap (+/-5 kb). Uses results/map_intergenic_by_date.tsv.gz."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
CH = [f"chr{i}" for i in range(1, 20)]
Mp = pd.read_csv("results/map_intergenic_by_date.tsv.gz", sep="\t")
mean = Mp[Mp.mark == "ub"].groupby(["cls", "chrom", "mb"]).lr.mean()
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
G = G[G.in_model & G.log2FoldChange.notna() & G.chrom.isin(CH)].copy()
G["mb"] = ((G.start + G.end) // 2) // 1_000_000; G["loglen"] = np.log10(G.end - G.start); G["logbm"] = np.log2(G.baseMean + 1)
upb = pd.read_csv("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
own = []
for c, g in G.groupby("chrom"):
    u = upb[upb.chrom == c].sort_values("s"); ss, ee = u.s.to_numpy(), np.sort(u.e.to_numpy())
    lo = np.searchsorted(ee, g.start.to_numpy() - 5000); hi = np.searchsorted(ss, g.end.to_numpy() + 5000)
    own.append(pd.Series((hi - lo) > 0, index=g.index))
G["own_any"] = pd.concat(own).astype(int)
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["chrom", "start", "adult_ctrl", "adult_change"])
pc["mb"] = pc.start // 1_000_000; pc = pc.groupby(["chrom", "mb"])[["adult_ctrl", "adult_change"]].mean().reset_index()
def per_mb(path, name):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"]); b["mb"] = ((b.s + b.e) // 2) // 1_000_000
    return b.groupby(["chrom", "mb"]).size().rename(name).reset_index()
ac = per_mb("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed", "n_ac")
up = per_mb("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", "n_ubup")
rows = []
for cls in ["inter", "genic"]:
    mp = mean.loc[cls].rename("ub_map").reset_index()
    D = G.merge(mp, on=["chrom", "mb"]).merge(pc, on=["chrom", "mb"], how="left").merge(ac, on=["chrom", "mb"], how="left").merge(up, on=["chrom", "mb"], how="left")
    D[["n_ac", "n_ubup"]] = D[["n_ac", "n_ubup"]].fillna(0); D = D.dropna(subset=["adult_ctrl"])
    for sub, d in [("all genes", D), ("no own ub-up within 5 kb", D[D.own_any == 0])]:
        f = "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change + own_any + C(chrom)"
        if sub != "all genes":
            f = f.replace(" + own_any", "")
        fit = smf.ols(f, d).fit(cov_type="cluster", cov_kwds={"groups": d.chrom})
        rows.append({"map": cls, "genes": sub, "n": int(fit.nobs), "coef": round(fit.params["ub_map"], 4), "se": round(fit.bse["ub_map"], 4)})
R = pd.DataFrame(rows); R.to_csv("results/map_intergenic_rna_own.tsv", sep="\t", index=False); print(R.to_string(index=False))
