# research/reviews/opus_audit/meth_result5/code/part1b_null_coupling.py
"""Part 1b. How much 5mC/5hmC anticorrelation (section 05 quadrant) appears
in contrasts with no genotype difference? Within-genotype pool contrasts
(same genotype, different batch, same sex) versus the genotype contrasts,
computed on the same gene-body counts (Astra's adult count release)."""
import itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import COUNTS, write

rec = pd.read_csv(COUNTS / "adult_genes_records.tsv.gz", sep="\t")
rec = rec[rec["analysis"].astype(str) == "True"]
def frac(s, mark):
    return rec[f"evoC-Bap1-{s}_{mark}"] / rec[f"evoC-Bap1-{s}_total_c"]
contrasts = []
for g in ("ctrl", "mut"):
    for sex in ("F", "M"):
        contrasts.append((f"within {g} {sex}: B2 - B1", f"{g}-{sex}-B2", f"{g}-{sex}", "null"))
    for b in ("", "-B2"):
        contrasts.append((f"within {g} batch{b or '-B1'}: M - F", f"{g}-M{b}", f"{g}-F{b}", "null"))
for p in ("F", "M", "F-B2", "M-B2"):
    contrasts.append((f"genotype pair {p}: mut - ctrl", f"mut-{p}", f"ctrl-{p}", "genotype"))
rows = []
for name, a, b, kind in contrasts:
    dm = 100 * (frac(a, "mc") - frac(b, "mc")); dh = 100 * (frac(a, "hmc") - frac(b, "hmc"))
    ok = np.isfinite(dm) & np.isfinite(dh)
    dm, dh = dm[ok], dh[ok]
    rows.append({"contrast": name, "kind": kind, "n_genes": int(ok.sum()),
                 "spearman_dmC_dhmC": spearmanr(dm, dh).statistic,
                 "pct_Q4_mC_up_hmC_down": 100 * ((dm > 0) & (dh < 0)).mean(),
                 "pct_Q2_mC_down_hmC_up": 100 * ((dm < 0) & (dh > 0)).mean(),
                 "mean_dmC": dm.mean(), "mean_dhmC": dh.mean(),
                 "sd_dmC": dm.std(), "sd_dhmC": dh.std()})
out = pd.DataFrame(rows)
write(out, "p1b_within_genotype_coupling.tsv")
print(out.to_string())
