# research/investigations/ub_composition/code/map_pc1.py
"""Correlate the 1 Mb quiet-chromatin ub map with control PC1, mutant-control PC1 change and gene density."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
M = pd.read_csv("specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = M[(M.mark == "H2AK119ubLate") & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean().rename("ub_map")
me1 = M[M.mark.str.startswith("H3K27me1") & (M.quiet_bp >= 200000)].groupby(["chrom", "mb"]).lr.mean().rename("me1_map")
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["chrom", "start", "adult_ctrl", "adult_change", "P13_ctrl", "P13_change", "ntss"])
pc["mb"] = pc.start // 1_000_000
P = pc.groupby(["chrom", "mb"]).agg(adult_ctrl=("adult_ctrl", "mean"), adult_change=("adult_change", "mean"),
                                    P13_ctrl=("P13_ctrl", "mean"), P13_change=("P13_change", "mean"), ntss=("ntss", "sum"))
D = pd.concat([ub, me1], axis=1).join(P, how="inner").dropna(subset=["ub_map"])
res = {k: round(spearmanr(D.ub_map, D[k], nan_policy="omit")[0], 3) for k in ["adult_ctrl", "adult_change", "P13_ctrl", "P13_change", "ntss", "me1_map"]}
print("n", len(D), res)
# within control-PC1 quintiles, does adult PC1 change still track the map?
D["q"] = pd.qcut(D.adult_ctrl, 5, labels=False)
print(D.groupby("q").apply(lambda g: pd.Series({"n": len(g), "mean_map": g.ub_map.mean(), "rho_change": spearmanr(g.ub_map, g.adult_change)[0]}), include_groups=False).round(3))
D.to_csv("results/map_pc1.tsv", sep="\t")
