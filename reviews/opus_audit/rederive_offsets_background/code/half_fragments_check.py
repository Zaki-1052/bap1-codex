# research/reviews/opus_audit/rederive_offsets_background/code/half_fragments_check.py
"""Quantify the effect of the TLEN>0 filter in research/code/opus/bam_fragments.py.
The work/retained/opus/fragments/ parquets keep read-1 records of proper pairs with TLEN > 0,
i.e. only pairs whose read 1 is the leftmost mate (~half of all pairs). Compare, per library,
raw/MAPQ>=30 counts against the full-pair counts in other_assays (counts_*_pairs.tsv), and the
pair-level log2 mut/ctrl class-share changes computed from (i) my counts on the half parquets
and (ii) other_assays full-pair counts, for P12 H2AK119ub, P12 H3K27me3 and RING1B."""
import glob, time
import numpy as np, pandas as pd
OA = "/data2/codex/research/investigations/ub_composition/other_assays/results"
mine = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob("results/shards/counts_*.tsv")]).set_index("name")
ring = {"Ring1Bctrl1": "RING1B_260810_1_ctrl", "Ring1Bmut1": "RING1B_260810_2_mut", "Ring1Bctrl2": "RING1B_260810_3_ctrl",
        "Ring1Bmut2": "RING1B_260810_4_mut", "Ring1Bctrl3": "RING1B_260810_5_ctrl", "Ring1Bmut3": "RING1B_260810_6_mut",
        "Ring1Bctrl4": "RING1B_260430_9_ctrl", "Ring1Bmut4": "RING1B_260430_10_mut"}
CL = ["me3_only", "bivalent", "active", "ub_other", "flank", "quiet_genic", "quiet_inter"]
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
rows, eff = [], []
for f in ["counts_H2AK119ub_P12_pairs.tsv", "counts_H3K27me3_P12_pairs.tsv", "counts_RING1B_adult_pairs.tsv"]:
    o = pd.read_csv(f"{OA}/{f}", sep="\t")
    o["mine"] = o["sample"].map(lambda s: ring.get(s, s))
    for _, r in o.iterrows():
        m = mine.loc[r.mine]
        rows.append(dict(sample=r["sample"], parquet=m.path.split("/")[-1], full_n_all=r.n_all, half_n_raw=m.n_raw,
                         ratio_raw=m.n_raw / r.n_all, ratio_q30=m.n_mapq30 / r.n_q30, ratio_unique=m.n_unique / r.n_unique))
    o["readable_full"] = o[[f"n_{c}" for c in CL]].sum(axis=1)
    for pair, g in o.groupby("pair"):
        c = g[g.genotype == "ctrl"].iloc[0]; mu = g[g.genotype == "mut"].iloc[0]
        mc, mm = mine.loc[c.mine], mine.loc[mu.mine]
        for cl in CL + ["quiet"]:
            if cl == "quiet":
                full = np.log2(((mu.n_quiet_genic + mu.n_quiet_inter) / mu.readable_full) / ((c.n_quiet_genic + c.n_quiet_inter) / c.readable_full))
                half = np.log2(((mm.quiet_genic + mm.quiet_inter) / mm.readable_total) / ((mc.quiet_genic + mc.quiet_inter) / mc.readable_total))
            else:
                full = np.log2((mu[f"n_{cl}"] / mu.readable_full) / (c[f"n_{cl}"] / c.readable_full))
                half = np.log2((mm[cl] / mm.readable_total) / (mc[cl] / mc.readable_total))
            eff.append(dict(assay=f.split("_pairs")[0].replace("counts_", ""), pair=pair, cls=cl, full=full, half=half, diff=half - full))
R = pd.DataFrame(rows); E = pd.DataFrame(eff)
pd.set_option("display.width", 250)
print(R.round(4).to_string())
R.to_csv("results/half_fragments_counts.tsv", sep="\t", index=False)
E.to_csv("results/half_fragments_effects.tsv", sep="\t", index=False)
S = E.groupby(["assay", "cls"]).agg(full_mean=("full", "mean"), half_mean=("half", "mean"), max_abs_pair_diff=("diff", lambda x: x.abs().max()))
S["mean_diff"] = S.half_mean - S.full_mean
print(S.round(4).to_string())
print("max |pair diff| overall:", round(E["diff"].abs().max(), 4), "; max |mean diff|:", round(S.mean_diff.abs().max(), 4))
