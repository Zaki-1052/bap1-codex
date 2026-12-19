# research/investigations/ub_composition/verify/compare.py
"""Compare the blind reimplementation and its variants with the original 50 bp results.

Reads ../results/library_shares.tsv, ../results/date_effects.tsv and
../results/counts_H2AK119ubLate.tsv (original), and verify/*.tsv (this check).
Writes comparison_*.tsv in verify/.
Usage: python -I compare.py   (run from verify/)
"""
import numpy as np
import pandas as pd

CLS = ["me3_only", "bivalent", "active", "ub_other", "flank", "quiet_genic", "quiet_inter"]
GROUPS = CLS + ["quiet", "outside_peaks"]

orig_lib = pd.read_csv("../results/library_shares.tsv", sep="\t", dtype={"date": str})
orig_lib = orig_lib[orig_lib.mark == "H2AK119ubLate"]
orig_cnt = pd.read_csv("../results/counts_H2AK119ubLate.tsv", sep="\t")
orig_eff = pd.read_csv("../results/date_effects.tsv", sep="\t", dtype={"date": str})
orig_eff = orig_eff[orig_eff.mark == "H2AK119ubLate"].set_index("date")
orig_eff["me3_only_minus_quiet"] = orig_eff.me3_only - orig_eff.quiet
orig_eff["me3_only_minus_active"] = orig_eff.me3_only - orig_eff.active
orig_eff = orig_eff.rename(columns={"ov_up": "ub_up_any", "ov_down": "ub_down_any"})

var_lib = pd.read_csv("variant_library_shares.tsv", sep="\t", dtype={"date": str})
var_eff = pd.read_csv("variant_date_effects.tsv", sep="\t", dtype={"date": str})

# 1. Library-level shares: log2(variant share / original share), and exact count agreement
rows = []
for v, sub in var_lib.groupby("variant", sort=False):
    m = sub.merge(orig_lib, on="srr", suffixes=("", "_o"))
    r = {"variant": v}
    for k in CLS:
        lr = np.log2(m[f"share_{k}"] / m[f"s_{k}"])
        r[f"{k}_mean_log2"] = lr.mean()
        r[f"{k}_maxabs_log2"] = lr.abs().max()
    for k, ko in [("ub_up_any", "ov_up"), ("ub_down_any", "ov_down")]:
        lr = np.log2(m[f"n_{k}"] / m[f"n_{ko}"])
        r[f"{k}_count_mean_log2"] = lr.mean()
    mc = sub.merge(orig_cnt, on="srr", suffixes=("", "_o"))
    r["libraries_with_identical_class_counts"] = int(np.all(
        np.stack([mc[f"n_{k}"].to_numpy() == mc[f"n_{k}_o"].to_numpy() for k in CLS]), axis=0).sum())
    r["max_abs_count_diff_any_class"] = int(max(
        (mc[f"n_{k}"] - mc[f"n_{k}_o"]).abs().max() for k in CLS))
    r["excluded_vs_unreadable_max_abs"] = int((mc["n_excluded"] - mc["n_unreadable"]).abs().max())
    rows.append(r)
lib_cmp = pd.DataFrame(rows)
lib_cmp.to_csv("comparison_library_shares.tsv", sep="\t", index=False)

# 2. Date effects: variant minus original, per class and date
out = []
cols = GROUPS + ["ub_up_any", "ub_down_any", "me3_only_minus_quiet", "me3_only_minus_active"]
for v, sub in var_eff.groupby("variant", sort=False):
    sub = sub.set_index("date")
    for g in cols:
        d = sub[g] - orig_eff.loc[sub.index, g]
        out.append({"variant": v, "group": g,
                    "variant_mean_over_dates": sub[g].mean(),
                    "original_mean_over_dates": orig_eff[g].mean(),
                    "diff_mean": d.mean(), "max_abs_diff_any_date": d.abs().max()})
eff_cmp = pd.DataFrame(out)
eff_cmp.to_csv("comparison_date_effects.tsv", sep="\t", index=False)

# 3. Territory bp per variant vs original
terr = pd.read_csv("../results/counts_H2AK119ubLate_territory.tsv", sep="\t", header=None,
                   index_col=0)[1]
vbp = pd.read_csv("variant_class_bp.tsv", sep="\t", index_col=0)
tc = vbp.copy()
tc["original_50bp"] = [terr.get(f"bp_{k}", terr.get("bp_unreadable") if k == "excluded" else np.nan)
                       for k in vbp.index]
tc.to_csv("comparison_class_bp.tsv", sep="\t")

pd.set_option("display.width", 250)
print(lib_cmp.round(4).T.to_string())
print(eff_cmp[eff_cmp.variant == "exact"].round(4).to_string(index=False))
print(eff_cmp.pivot(index="group", columns="variant", values="max_abs_diff_any_date").round(4).to_string())
print(tc.to_string())
