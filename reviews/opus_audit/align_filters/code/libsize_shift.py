# research/reviews/opus_audit/align_filters/code/libsize_shift.py
"""How much does each read filter move the DiffBind library-size factors by genotype?
For each run and setting: mean over pairs of log2(mutant/control) library size relative to the
same quantity at Q15 (the lab's DiffBind default). A positive shift lowers mutant normalized counts
at every site, pushing calls toward 'down'.
Usage: python libsize_shift.py"""
import numpy as np
import pandas as pd
S = "/data2/codex/work/scratch/opus_audit/align_filters/dbrep"
H = "/data2/codex/research/reviews/opus_audit/align_filters"
rows = []
for run in ["mecp2_adult", "ring1b_3rep", "p12ub_250823", "adultub_fullpeak"]:
    libs = pd.read_csv(f"{H}/code/runs/{run}.tsv", sep="\t")
    L = pd.read_csv(f"{S}/{run}_libsizes.tsv", sep="\t").merge(libs[["column", "condition", "pair"]], on="column")
    piv = L.pivot_table(index=["setting", "pair"], columns="condition", values="libsize_reads_div2", aggfunc="sum")
    lr = np.log2(piv["mut"] / piv["ctrl"]).unstack("setting")
    for s in lr.columns:
        d = lr[s] - lr["Q15"]
        rows.append({"run": run, "setting": s, "n_pairs": len(d), "mean_shift_vs_Q15": d.mean(), "min": d.min(), "max": d.max(),
                     "mean_frac_pairs_removed_ctrl": 1 - (L[(L.setting == s) & (L.condition == "ctrl")].libsize_reads_div2.sum() / L[(L.setting == "Q0") & (L.condition == "ctrl")].libsize_reads_div2.sum()),
                     "mean_frac_pairs_removed_mut": 1 - (L[(L.setting == s) & (L.condition == "mut")].libsize_reads_div2.sum() / L[(L.setting == "Q0") & (L.condition == "mut")].libsize_reads_div2.sum())})
t = pd.DataFrame(rows)
t.round(4).to_csv(f"{H}/results/libsize_genotype_shift.tsv", sep="\t", index=False)
print(t.round(3).to_string())
