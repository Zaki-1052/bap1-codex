# research/reviews/opus_redteam/code/haplotype_vs_map.py
"""Do segregating non-B6 haplotypes perturb the per-date 1 Mb H2AK119ub quiet maps?
For each date, dosage difference = mean O/E(mutant libs) - mean O/E(control libs) per Mb (libraries with a
mismatch table only). Deviation = date map - mean of the other three date maps. Report the per-date maps in
the identified blocks and the genome-wide association of deviation with dosage difference."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
S = Path("/data2/codex/work/scratch/opus/redteam")
W = pd.read_csv(OUT / "haplotype_oe_by_library.tsv.gz", sep="\t", index_col=[0, 1])
inv = pd.read_csv("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
ub = inv[(inv.mark == "H2AK119ubLate") & (inv.quiet_bp >= 200_000)].pivot_table(index=["chrom", "mb"], columns="date", values="lr")
ub = ub.dropna()
dates = list(ub.columns)
libs = {"2023-09-27": (["H2AK119ubLateMut1"], []), "2024-01-03": (["H2AK119ubLateMut2"], ["H2AK119ubLateCtrl2"]),
        "2024-07-25": (["H2AK119ubLateMut4"], ["H2AK119ubLateCtrl3", "H2AK119ubLateCtrl4"]),
        "2025-05-14": (["H2AK119ubLateMut5", "H2AK119ubLateMut6"], ["H2AK119ubLateCtrl5", "H2AK119ubLateCtrl6"])}
pd.set_option("display.width", 250)
for c, a, b in [("chr8", 30, 43), ("chr8", 50, 64), ("chr8", 64, 72), ("chr14", 85, 100), ("chr5", 66, 152), ("chr1", 51, 158), ("chr7", 82, 116)]:
    sub = ub.loc[c].loc[a:b - 1]
    print(f"{c}:{a}-{b} Mb ub map per date (n={len(sub)}):", sub.mean().round(3).to_dict(), "mean", round(sub.mean().mean(), 3))
rows = []
for d in dates:
    mu, ct = libs[d]
    if not mu or not ct:
        continue
    dos = W[mu].mean(axis=1) - W[ct].mean(axis=1)
    dev = ub[d] - ub[[x for x in dates if x != d]].mean(axis=1)
    j = pd.concat([dos.rename("dos"), dev.rename("dev")], axis=1).dropna()
    big = j[j.dos.abs() >= 5]
    rows.append({"date": d, "n_bins": len(j), "spearman_all": spearmanr(j.dos, j.dev)[0],
                 "n_bins_|dosage_diff|>=5": len(big),
                 "mean_dev_mut_more_nonB6": big[big.dos > 0].dev.mean(), "n_mut_more": int((big.dos > 0).sum()),
                 "mean_dev_ctrl_more_nonB6": big[big.dos < 0].dev.mean(), "n_ctrl_more": int((big.dos < 0).sum()),
                 "sd_dev_all": j.dev.std()})
R = pd.DataFrame(rows)
print(R.round(3).to_string(index=False))
R.to_csv(OUT / "haplotype_vs_map.tsv", sep="\t", index=False)
